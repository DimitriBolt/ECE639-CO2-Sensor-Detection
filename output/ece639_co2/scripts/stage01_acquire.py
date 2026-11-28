"""Assemble the 90-day ECE study using the existing archive plus missing rows.

Uses CO2Flux.Oracle; all remote operations are read-only. Original archives and
the Proposal are never modified. Exact raw Oracle Decimals stay in Parquet.
"""
from pathlib import Path
from datetime import datetime, timedelta, timezone
from collections import Counter
import hashlib
import json
import sys
import pyarrow as pa
import pyarrow.parquet as pq

CO2 = Path('/home/dimitri/PycharmProjects/CO2Flux')
OUT = Path(__file__).resolve().parents[1]
DATA = OUT/'data/stage01_2026-10-29'
ARCHIVE_ROOT = CO2/'Project_description/sensorDB/Row_data/LEO_West_full'
sys.path.insert(0, str(CO2/'Project_description/sensorDB'))
from co2_refresh import Oracle


def sha(p):
    with Path(p).open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def save(p, obj):
    p.write_text(json.dumps(obj, ensure_ascii=False, indent=2, default=str)+'\n')


def main():
    if (DATA/'acquisition.json').exists():
        print('Existing acquisition preserved.');return
    probe=json.loads((DATA/'live_source_inventory.json').read_text())
    end=max(datetime.fromisoformat(c['last_datetime']) for c in probe['inventory'])
    start=end.replace(hour=0,minute=0,second=0,microsecond=0)-timedelta(days=89)
    version=ARCHIVE_ROOT/json.loads((ARCHIVE_ROOT/'latest.json').read_text())['version']
    old=json.loads((version/'manifest.json').read_text())
    assert old['status']=='complete'
    result=dict(status='in_progress',start=start,end_inclusive=end,calendar_days=90,
                measurement_timezone='America/Phoenix',timezone_basis='Explicit user confirmation',
                archive=str(version),archive_manifest_sha256=sha(version/'manifest.json'),
                source_parts=[],queries=[],inventory=[],database_counts={},downloaded_rows=0,
                source_consistency='Archived rows from October 2 plus read-only supplement; not a single historical Oracle SCN snapshot.')
    # Reuse raw blocks overlapping this window. Verify every part actually used.
    for b in old['blocks']:
        if datetime.fromisoformat(b['end'])<=start or datetime.fromisoformat(b['start'])>end:
            continue
        for part in b['parts']:
            p=version/part['file'];assert p.is_file() and sha(p)==part['sha256']
            result['source_parts'].append(dict(path=str(p),table=b['table'],sha256=part['sha256'],source='existing_archive'))
    print('Verified and reused archive parts:',len(result['source_parts']),flush=True)
    db=Oracle()
    try:
        conn=db.connection();conn.call_timeout=120000
        with conn.cursor() as cur:cur.execute('SET TRANSACTION READ ONLY')
        query='''SELECT s.sensorid,s.sensorcode,s.datatablename,l.boxx,l.boxy,l.boxz,l.dlevel
             FROM leo_west.sensors s LEFT JOIN leo_west.locations l ON s.locationid=l.locationid
             WHERE s.sensorcode LIKE '%GMM222' OR s.sensorcode LIKE '%LI-7000' '''
        rows=db.select(query);result['queries'].append(dict(sql=query,params={}))
        candidates={}
        recent={(c['table'],c['sensorid']):c for c in probe['inventory']}
        for r in rows:
            table='LEO_WEST.'+str(r[2]).upper()
            if table not in old['schemas']:continue
            sid=int(r[0]);var=9 if table.endswith('.DATAVALUES') else 56
            c=dict(table=table,variableid=var,sensorid=sid,sensorcode=r[1],x=r[3],y=r[4],z=r[5],depth_level=r[6],
                   units='ppm' if var==9 else 'umol/mol',source_role='basalt' if var==9 else ('calibration_reference' if 'Standard' in str(r[1]) else 'air'))
            c['last_datetime']=recent.get((table,sid),{}).get('last_datetime')
            candidates[(table,sid)]=c
        # Include any actual channel whose code was absent from the naming query.
        for key,c in recent.items():
            if key not in candidates:
                candidates[key]=dict(c,units='ppm' if c['variableid']==9 else 'umol/mol',source_role='other_CO2')
        for table,var in [('LEO_WEST.DATAVALUES',9),('LEO_WEST.DATAVALUESLICOR',56)]:
            channels=[c for (t,s),c in candidates.items() if t==table]
            absent=[c['sensorid'] for c in channels if c['last_datetime'] is None]
            if absent:
                sql=f'SELECT sensorid,MAX(localdatetime) FROM {table} WHERE variableid=:vid AND sensorid IN ({",".join(map(str,absent))}) GROUP BY sensorid'
                result['queries'].append(dict(sql=sql,params={'vid':var}))
                for sid,last in db.select(sql,{'vid':var}):candidates[(table,int(sid))]['last_datetime']=last
            countsql=f'''SELECT sensorid,COUNT(*) FROM {table} WHERE variableid=:vid
                        AND localdatetime>=:start_time AND localdatetime<=:end_time GROUP BY sensorid'''
            params=dict(vid=var,start_time=start,end_time=end)
            result['queries'].append(dict(sql=countsql,params=params))
            counts={str(int(s)):int(n) for s,n in db.select(countsql,params)}
            result['database_counts'][table]=counts
            # For already exported channels fetch only newer timestamps. For all
            # other channels fetch only the requested 90-day interval.
            clauses=[];qparams=dict(params)
            for c in channels:
                sid=c['sensorid']
                if str(sid) not in counts:continue
                bound=old['bounds'].get(table,{}).get(str(sid))
                if bound:
                    key=f'last_{sid}';qparams[key]=datetime.fromisoformat(bound['last'])
                    clauses.append(f'(sensorid={sid} AND localdatetime>:{key})')
                else:clauses.append(f'sensorid={sid}')
            columns=[c['name'] for c in old['schemas'][table]]
            sql='SELECT '+','.join('"'+c+'"' for c in columns)+f''' FROM {table}
                WHERE variableid=:vid AND localdatetime>=:start_time AND localdatetime<=:end_time
                AND ({' OR '.join(clauses)}) ORDER BY localdatetime,valueid'''
            result['queries'].append(dict(sql=sql,params=qparams))
            prefix=table.split('.')[-1].lower();partsfile=DATA/f'{prefix}_supplement_manifest.json'
            if partsfile.exists():
                parts=json.loads(partsfile.read_text())
                for x in parts:assert sha(x['path'])==x['sha256']
                result['source_parts'].extend(parts)
                print('Reusing completed supplement',prefix,flush=True)
                continue
            parts=[]
            for i,batch in enumerate(db.stream(sql,qparams)):
                arrays={col.lower():[row[k] for row in batch] for k,col in enumerate(columns)}
                p=DATA/'raw_supplement'/f'{prefix}_{i:04d}.parquet';p.parent.mkdir(exist_ok=True)
                if p.exists():raise FileExistsError(f'Unconfirmed part exists: {p}')
                pq.write_table(pa.Table.from_pydict(arrays),p,compression='zstd')
                parts.append(dict(path=str(p),table=table,rows=len(batch),sha256=sha(p),source='read_only_supplement'))
                result['downloaded_rows']+=len(batch)
                print(prefix,'saved rows',sum(x['rows'] for x in parts),flush=True)
            save(partsfile,parts);result['source_parts'].extend(parts)
        result['inventory']=list(candidates.values())
        result['status']='complete';result['completed_at_utc']=datetime.now(timezone.utc).isoformat()
        result['source_script_sha256']=sha(__file__)
        save(DATA/'acquisition.json',result)
        print('Acquisition completed. Channels:',len(result['inventory']),flush=True)
    except Exception as e:
        import re
        result['status']='failed';result['exception_type']=type(e).__name__
        result['error_codes']=re.findall(r'(?:ORA|DPI|DPY)-\d+',str(e))
        save(DATA/'acquisition_incomplete.json',result)
        print('Acquisition stopped:',type(e).__name__,result['error_codes'],flush=True)
        raise
    finally:db.close()


if __name__=='__main__':main()

"""Read-only SensorDB availability probe using CO2Flux's existing connector.

Run with PYTHONDONTWRITEBYTECODE=1 and CO2Flux's documented Oracle library path.
Writes only into the ECE 639 output directory. Never prints credentials.
"""
from pathlib import Path
import json
import sys
from datetime import datetime, timezone

CO2 = Path('/home/dimitri/PycharmProjects/CO2Flux')
OUT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(CO2 / 'Project_description/sensorDB'))
from co2_refresh import Oracle


def main():
    target = OUT / 'data' / 'stage01_2026-10-29'
    target.mkdir(parents=True, exist_ok=True)
    result_path = target / 'live_source_inventory.json'
    if result_path.exists():
        print('Existing successful probe retained:', result_path)
        return
    db = Oracle()
    result = {'queried_at_utc': datetime.now(timezone.utc).isoformat(),
              'connector': str(CO2 / 'Project_description/sensorDB/co2_refresh.py'),
              'queries': [], 'inventory': []}
    try:
        conn = db.connection()
        conn.call_timeout = 60000
        with conn.cursor() as cur:
            cur.execute('SET TRANSACTION READ ONLY')
        print('Read-only connection established.', flush=True)
        result['database_timezones'] = db.select('SELECT DBTIMEZONE, SESSIONTIMEZONE FROM dual')
        # Probe recent rows first. The cutoff precedes the last verified local
        # snapshot, so it cannot exclude the network's actual latest timestamp.
        # Avoid COUNT(*) across fourteen years merely to establish freshness.
        from datetime import datetime as dt
        probe_floor = dt(2026, 10, 1)
        result['probe_floor'] = probe_floor.isoformat()
        for table, var in [('LEO_WEST.DATAVALUES', 9), ('LEO_WEST.DATAVALUESLICOR', 56)]:
            sql = f'''SELECT dv.sensorid, MIN(dv.localdatetime), MAX(dv.localdatetime), COUNT(*)
                      FROM {table} dv WHERE dv.variableid=:vid
                      AND dv.localdatetime>=:floor_date GROUP BY dv.sensorid'''
            result['queries'].append({'sql': sql, 'params': {'vid': var, 'floor_date':probe_floor}})
            rows = db.select(sql, {'vid': var, 'floor_date':probe_floor})
            for sid, first, last, count in rows:
                result['inventory'].append(dict(table=table, variableid=var, sensorid=int(sid),
                                                first_datetime_in_probe=first, last_datetime=last, records_since_probe_floor=int(count)))
            print(table, 'channels', len(rows), 'latest', max(r[2] for r in rows), flush=True)
        sql = '''SELECT s.sensorid,s.sensorcode,s.datatablename,l.localx,l.localy,l.localz,
                        l.boxx,l.boxy,l.boxz,l.dlevel
                 FROM leo_west.sensors s LEFT JOIN leo_west.locations l ON s.locationid=l.locationid'''
        result['queries'].append({'sql': sql, 'params': {}})
        meta = {int(r[0]): dict(zip(['sensorcode','metadata_table','localx','localy','localz','boxx','boxy','boxz','dlevel'],r[1:])) for r in db.select(sql)}
        for c in result['inventory']:
            c.update(meta.get(c['sensorid'], {}))
        result['variables'] = db.select('''SELECT v.variableid,v.nodatavalue,u.unitsabbreviation
                  FROM leo_west.variables v JOIN leo_west.units u ON v.variableunitsid=u.unitsid
                  WHERE v.variableid IN (9,56)''')
        result['measurement_timezone'] = 'LOCALDATETIME has no offset; measurement timezone not verified. Database/session zones are not evidence of measurement timezone.'
        result_path.write_text(json.dumps(result, ensure_ascii=False, indent=2, default=str)+'\n')
        print('Saved', result_path, flush=True)
    except Exception as exc:
        import re
        codes = re.findall(r'(?:ORA|DPY|DPI)-\d+', str(exc))
        failure = {'queried_at_utc':result['queried_at_utc'], 'exception_type':type(exc).__name__,
                   'error_codes':codes, 'probe_completed':False}
        stamp = datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S')
        (target/f'source_probe_failure_{stamp}.json').write_text(json.dumps(failure,indent=2)+'\n')
        print('Source probe failed:', failure, flush=True)
        raise SystemExit(2)
    finally:
        db.close()


if __name__ == '__main__':
    main()

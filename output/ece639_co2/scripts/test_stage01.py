"""Small regression checks for scientific boundaries, no detector tests."""
import unittest
import numpy as np
import pandas as pd
from stage01_analysis import prepare_channel, window_features


def sample(values, times=None):
    return pd.DataFrame(dict(sensorid=1,valueid=np.arange(len(values)),concentration=values,
        timestamp=pd.to_datetime(times) if times is not None else pd.date_range('2026-08-01',periods=len(values),freq='15min')))


class WindowChecks(unittest.TestCase):
    def features(self,g,n=4):
        return window_features(prepare_channel(g,900)[0],n,900)

    def test_population_variance(self):
        f=self.features(sample([1.,2.,3.,4.])).iloc[0]
        self.assertAlmostEqual(f['mean'],2.5)
        self.assertAlmostEqual(f.variance,1.25)
        self.assertAlmostEqual(f['std'],np.sqrt(1.25))
        self.assertAlmostEqual(f.sampled_span_hours,.75)
        self.assertAlmostEqual(f.nominal_duration_hours,1.)

    def test_invalid_observations_are_barriers(self):
        for invalid in [-9999.,-79990.,np.nan,0.,-1.]:
            f=self.features(sample([1.,2.,3.,4.,invalid,5.,6.,7.,8.]))
            self.assertEqual(len(f),2)
            self.assertTrue((f.sampled_span_hours==.75).all())

    def test_real_gap_is_not_compressed(self):
        t=list(pd.date_range('2026-08-01',periods=4,freq='15min'))+list(pd.date_range('2026-08-01 02:00',periods=4,freq='15min'))
        self.assertEqual(len(self.features(sample(np.arange(1.,9.),t))),2)

    def test_duplicate_handling(self):
        g=sample([1.,2.,3.,4.]);equal=pd.concat([g,g.iloc[[1]]],ignore_index=True)
        self.assertEqual(len(self.features(equal)),1)
        conflict=equal.copy();conflict.loc[4,'concentration']=2.1
        self.assertEqual(len(self.features(conflict)),0)

    def test_partition_and_embargo(self):
        g=sample(np.arange(1.,41.),pd.date_range('2026-09-14 23:00',periods=40,freq='15min'))
        f=self.features(g)
        cross=f[(f.start<pd.Timestamp('2026-09-15'))&(f.end>=pd.Timestamp('2026-09-15'))]
        self.assertEqual(len(cross),3)
        self.assertFalse(cross.eligible_for_future_split.any())
        cal=f[(f.split=='calibration')&f.eligible_for_future_split]
        self.assertTrue((cal.start>=pd.Timestamp('2026-09-15 04:00')).all())

    def test_plateau_values_preserved(self):
        f=self.features(sample([5000.,5001.,4999.,5000.]))
        self.assertEqual(len(f),1)
        self.assertTrue(f.high_plateau_candidate.iloc[0])


if __name__=='__main__':unittest.main(verbosity=2)

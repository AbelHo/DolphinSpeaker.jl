import unittest

import numpy as np

from inputs import GROUPS, ROLES, for_record
from morphology import NF, NT
from rank import translate
from replay_rank import direct_geometry, equivalent_score, percentile


def box(a,b,lo,hi):
    return [a,b,lo,hi,.2,0,(a+b)/2,0]


class NuisanceTests(unittest.TestCase):
    def test_outer_fit_roles_have_no_calibration_or_held_date(self):
        for g,split in ROLES.items():
            cal=split["calibration"]
            self.assertFalse(set((g,cal)) & set(split["fit"]))
            for record_group in (g,cal):
                roles=for_record(record_group,"fixture")
                self.assertIn(split["fit"],[x.generator for x in roles])
                self.assertEqual(len(roles),4)
                self.assertTrue(all(record_group not in r.generator for r in roles))
            for fit_group in split["fit"]:
                partner,=set(split["fit"])-{fit_group}
                self.assertIn(partner,[x.generator for x in for_record(fit_group,"fixture") if x.fitting])

    def test_geometry_group_is_direct_and_keeps_separate_short_calls(self):
        x=np.array([box(.10,.45,2000,2600),box(.39,.46,2030,2570),box(.46,.54,2010,2600),
                    box(.43,.51,7200,8000),box(.54,.62,2010,2600)])
        reps=direct_geometry(x,np.arange(len(x)))
        np.testing.assert_array_equal(reps,[0,0,2,3,4])

    def test_midrank_and_projection_clip_outside_calibration_support(self):
        x=np.array([1.,1.,2.,3.])
        q=percentile(x,np.array([0,1,2,3,4]))
        np.testing.assert_allclose(q,[0.,.25,.625,.875,1.])
        np.testing.assert_allclose(equivalent_score(np.array([.1,.5,.9]),q),[.1,.3,.6,.8,.9])

    def test_patch_translation_does_not_wrap(self):
        x=np.zeros((1,NT,NF),np.float32)
        x[0,0,NF-1] = 8
        x[0,1,1] = 2
        y=translate(x.reshape(1,NT*NF),1,1).reshape(1,NT,NF)
        self.assertEqual(y.sum(),2)
        self.assertEqual(y[0,2,2],2)


if __name__=="__main__":
    unittest.main()

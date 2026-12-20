"""Self-contained regression and edge-case tests (no experimental data)."""
import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess
import csv

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from utils import crossing, auc, parse_table, read_curves
from calculate_threshold_crossing import analyze as threshold_analysis
from calculate_growth_delay import analyze as delta_analysis
from calculate_interaction_contrast import analyze as interaction_analysis, classify
from calculate_auc import analyze as auc_analysis


class TestMetrics(unittest.TestCase):
    def test_crossing(self):
        self.assertAlmostEqual(crossing([0,10,30],[.1,.3,.7],.4)[0],15)
        self.assertAlmostEqual(crossing([0,10,20,30],[.1,.5,.2,.5],.4)[0],7.5)
        self.assertEqual(crossing([0,10],[.4,.5],.4),(0,"at_or_above_initial"))
        self.assertEqual(crossing([0,10],[.1,.4],.4),(10,"crossed"))
        self.assertEqual(crossing([0,10],[.1,.3],.4),(None,"not_reached"))

    def test_auc(self):
        self.assertAlmostEqual(auc([0,5,20],[.1,.3,.7]),8.5)

    def test_missing_incomplete_and_no_crossing(self):
        rows=[
            ["Time_min","Glu_KSY1none_KSY2none_r1","Glu_KSY1none_KSY2none_r2",
             "Glu_KSY1none_KSY2none_r3","Glu_noyeast_r1"],
            ["","P001","P001","P001","P001"],
            [0,"",.1,.1,.03],
            [10,"","",.2,.03],
            [20,"",.6,.3,.03]]
        curves,n= parse_table(rows,"test","")
        self.assertEqual(n,1)
        records,summary,_=threshold_analysis(curves,[.4])
        self.assertEqual([r["crossing_status"] for r in records],["missing","incomplete","not_reached"])
        self.assertEqual(summary[0]["recorded"],1)
        self.assertEqual(summary[0]["crossed"],0)
        a,_,_=auc_analysis(curves)
        self.assertIsNone(a[0]["AUC"])
        self.assertIsNone(a[1]["AUC"])
        self.assertAlmostEqual(a[2]["AUC"],4)

    def test_category_boundaries(self):
        self.assertEqual([classify(x,50) for x in [-51,-50,0,50,51,None]],
                         ["negative","near_zero","near_zero","near_zero","positive","NE"])

    def test_bad_headers_time_and_duplicates(self):
        with self.assertRaises(ValueError):
            parse_table([["Time","Wrong"],[0,.1],[1,.2]],"test","")
        with self.assertRaises(ValueError):
            parse_table([["Time","Glu_KSY1none_KSY2none_r1"],[0,.1],[0,.2]],"test","")
        f=ROOT/"examples/example_OD600.csv"
        with self.assertRaises(ValueError):
            read_curves([f,f])

    def test_no_plate_row(self):
        c,_=parse_table([["Time_min","Glu_KSY1none_KSY2none_r1"],[0,.1],[10,.2]],"test","")
        self.assertEqual(c[0].plate,"")
        self.assertEqual(c[0].time,[0,10])

    def test_inconsistent_auc_windows(self):
        a,_=parse_table([["Time","Glu_KSY1none_KSY2none_r1"],[0,.1],[10,.2]],"one","")
        b,_=parse_table([["Time","Gal_KSY1none_KSY2none_r1"],[0,.1],[20,.2]],"two","")
        with self.assertRaises(ValueError):
            auc_analysis(a+b)

    def test_cli(self):
        with TemporaryDirectory() as work:
            o=Path(work)
            def invoke(script,*args):
                subprocess.run([sys.executable,str(ROOT/script),*map(str,args),"--out",work],check=True,capture_output=True)
            invoke("calculate_threshold_crossing.py",ROOT/"examples/example_OD600.csv","--thresholds",0.2,0.3,0.4,0.5,0.6,0.7,0.8,1.0)
            invoke("calculate_growth_delay.py",o/"threshold_crossings.csv")
            invoke("calculate_interaction_contrast.py",o/"deltaT_summary.csv",o/"deltaT_replicates.csv")
            invoke("calculate_auc.py",ROOT/"examples/example_OD600.csv")
            def read(name):
                with (o/name).open(newline="") as f: return list(csv.DictReader(f))
            d=read("interaction_details.csv")[0]
            self.assertEqual(d["category"],"positive")
            self.assertAlmostEqual(float(d["interaction"]),70,places=2)
            r=read("interaction_replicates.csv")
            self.assertEqual(r[-1]["I_matched"],"")
            self.assertEqual(r[-1]["I_mean_glu"],"")
            self.assertEqual(int(d["n_matched"]),2)
            s=read("AUC_summary.csv")
            baseline=next(v for v in s if v["architecture"]==v["RBP"]=="none")
            self.assertAlmostEqual(float(baseline["double_deltaAUC"]),0)
            # Raising threshold beyond all curves yields NE, not zero.
            invoke("calculate_interaction_contrast.py",o/"deltaT_summary.csv",o/"deltaT_replicates.csv","--threshold",1.0)
            self.assertEqual(read("interaction_details.csv")[0]["category"],"NE")


if __name__=="__main__":
    unittest.main()

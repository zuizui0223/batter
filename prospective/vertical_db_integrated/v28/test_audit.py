import tempfile, pathlib, unittest
from audit_vertical_sources import bdffp,thayatal
class Test(unittest.TestCase):
 def test_bdffp_revisit_and_zero(self):
  with tempfile.TemporaryDirectory() as d:
   p=pathlib.Path(d)/'x.csv'
   p.write_text('Season,Location,Transect,Distance,Habitat,Species,No.\nEdge1,Cabo Frio,1,0,U,CB,0\nEdge1,Cabo Frio,1,0,C,CB,4\nEdge2,Cabo Frio,1,0,U,CB,5\n')
   x=bdffp(p); self.assertEqual(x['distinct_sites'],1); self.assertEqual(x['matched_site_periods'],1); self.assertEqual(x['explicit_zero_cells'],1); self.assertEqual(x['complete_matrix_sites_all_observed_periods'],0);self.assertEqual(x['formally_promoted_sites'],0)
 def test_duplicate(self):
  with tempfile.TemporaryDirectory() as d:
   p=pathlib.Path(d)/'x.csv';p.write_text('site,period,layer,native_taxon,call_sequences\n1,1,U,X,2\n1,1,U,X,2\n')
   with self.assertRaises(ValueError): thayatal(p)
 def test_no_effort_no_promotion(self):
  with tempfile.TemporaryDirectory() as d:
   p=pathlib.Path(d)/'x.csv';p.write_text('site,period,layer,native_taxon,call_sequences\n1,1,U,X,2\n1,1,C,X,0\n')
   x=thayatal(p);self.assertEqual(x['complete_matrix_site_periods'],1);self.assertFalse(x['verified_actual_effort']);self.assertEqual(x['formally_promoted_sites'],0)
if __name__=='__main__': unittest.main()

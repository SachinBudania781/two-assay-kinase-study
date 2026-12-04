import unittest
from collections import defaultdict

from kinase_study.reagents import matches, project_construct, resolve, Unresolved
from kinase_study.select import choose, menus, order_key


def reagent(panel, name, alt, state="unspecified", position=10):
    return dict(panel=panel, id=name, gene="K", canonical_accession="U", variant=name, wt="K",
                ref="A", position=position, alt=alt, mutation=f"A{position}{alt}",
                state=state, dose_nm=1000, status="resolved")


def pair(name, drug, cell):
    return dict(id=name, compound=drug, source="file", batch="batch", wt_cell="W"+cell, variant_cell="V"+cell)


class ReagentTests(unittest.TestCase):
    def test_projection_can_shift_isoform_numbering_and_reject_ambiguous_matches(self):
        self.assertEqual(project_construct("MADCQ", "MMADCQ", "A2/Q5"), (2,5,3))
        for canonical, bounds in (("ADCQADCQ","A2/Q5"), ("MADCQ","C2/Q5"), ("MACQ","A2/Q5")):
            with self.assertRaises(Unresolved):
                project_construct("MADCQ", canonical, bounds)

    def test_wildtype_must_cover_the_canonical_position(self):
        def record(accession, desc, bounds):
            return dict(row=2, Species="Human", **{"Accession Number":accession,
                        "Construct Description":desc, "AA Start/Stop":bounds})
        catalog = {"V":[record("I","Mutation (A2G)","A2/Q5")], "K":[record("I","Wild Type","D3/Q5")]}
        canonical = {"K":dict(accession="U", sequence="MMADCQ", version=1, gene_ids=set())}
        r = dict(status="", gene="K", mutation="A2G", state="unspecified", ensembl="",
                 variant="V", wt="K", canonical_accession="U")
        resolve(r, catalog, canonical, {"I":"MADCQ"})
        self.assertEqual((r["position"],r["status"]), (3,"wt_construct_outside_site"))

    def test_match_state_dose_and_reagent_identity(self):
        a=reagent("A","a","G")
        b=reagent("B","b","G")
        def linked(records):
            return list(matches({"a":a},{v["id"]:v for v in records}))
        self.assertEqual(linked([b])[0]["status"],"unique_match")
        self.assertEqual(linked([b|{"state":"phosphorylated"}, b|{"id":"c","dose_nm":100}])[0]["status"],
                         "missing_target_match")
        self.assertEqual({r["status"] for r in linked([b,b|{"id":"c"}])},{"ambiguous_target_match"})

    def test_a_only_selection_and_distinct_anchors(self):
        wide, narrower = reagent("A","wide","G"), reagent("A","narrow","C")
        b = reagent("B","b","G")
        evidence = [pair(name,drug,str(n)) for name,drugs in
                    [("wide","xyz"),("narrow","xy"),("b","xxy")] for n,drug in enumerate(drugs)]
        menu, duplicates = menus(evidence)
        self.assertEqual(len(duplicates),1)
        links=defaultdict(list, wide=[dict(status="unique_match",b_id="b")],narrow=[dict(status="unique_match",b_id="b")])
        _,sites,anchors=choose([narrower,b,wide],menu,links)
        self.assertEqual((sites[0]["a_id"],sites[0]["status"]),("wide","insufficient_shared_ids"))
        self.assertEqual([r["compound"] for r in anchors],["y"])
        menu["b"]["z"]=pair("b","z","7")
        self.assertEqual(choose([wide,narrower,b],menu,links)[1][0]["status"],"pass")
        links["wide"]=[dict(status="missing_target_match",b_id="")]
        self.assertEqual(choose([wide,narrower,b],menu,links)[1][0]["status"],"missing_target_match")

    def test_registered_source_tiebreaks(self):
        a=reagent("A","a","G")
        non=a|{"state":"nonphosphorylated"}
        phosph=a|{"state":"phosphorylated"}
        self.assertEqual(order_key(a,2),order_key(non,2))
        self.assertLess(order_key(non,2),order_key(phosph,2))
        self.assertLess(order_key(phosph,3),order_key(non,2))
        self.assertLess(order_key(a|{"mutation":"A10C"},2),order_key(a,2))
        self.assertLess(order_key(a,2),order_key(a|{"variant":"z"},2))

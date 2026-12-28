"""A restored passing score must not silently erase any issued adverse control."""
from copy import deepcopy
import unittest

from .catalogue import load
from .experiments import replay
from . import clock_memory as cm


class ClockEvidenceTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.lab=load()

    def test_selected(self):
        for name in cm.CHECKS:
            result=replay(self.lab,name+".v1")
            self.assertEqual(result["evidence_mode"],"archive_verification")
        self.assertIn("present-return.v1",self.lab.impact(["spring-contact.v12"])["experiments"])

    def test_sweep(self):
        study="present-sweep.v1"
        result=replay(self.lab,study)
        self.assertEqual(result["evidence_mode"],"archive_verification")
        previous=deepcopy(self.lab.studies["present-internal.v1"].record)
        previous["results"]["128_1721_-74"]["readings"]["99"]["right"][0]=float("nan")
        with self.assertRaises(ValueError):
            cm.sweep(self.lab.studies[study].record,previous)

    def test_meter_boundaries(self):
        study="present-origin.v1"
        result=replay(self.lab,study)
        self.assertEqual(result["evidence_mode"],"archive_verification")
        previous=self.lab.studies["present-guide.v1"].record
        for key in ("joint","64_100","128_100"):
            altered=deepcopy(self.lab.studies[study].record)
            altered["results"][key]["perfect"]="1"
            with self.assertRaises(ValueError):
                cm.origin(altered,previous)
        altered=deepcopy(previous)
        altered["results"]["64_24"]["readings"]["100"]["momentum"][3][0]=0.
        with self.assertRaises(ValueError):
            cm.origin(self.lab.studies[study].record,altered)

    def test_independent_arrivals(self):
        readings=replay(self.lab,"present-veto.v1")["skew"]
        self.assertEqual(len(readings),9)
        self.assertEqual(readings["before_after"]["duplicate"],
                         readings["after_before"]["duplicate"])
        self.assertEqual(readings["centre_centre"]["wide"],[116,12,0,12])

    def test_reject_changed_witnesses(self):
        examples=[
            ("present-hold",("0","records","32_417_-7_normal",0,"full","intervals",1,0),0),
            ("present-work",("851_75","records","851_75",0,"full","energy"),.000011),
            ("present-work-check",("128_75","records","128_75",0,"work","full"),5.),
            ("present-crossing",("full_cubic_one","controls","scale"),0.),
            ("present-length",("16","minimum",0),-1.),
            ("present-spectrum",("64_1669_47","contact","work",0),1000.),
            ("present-balance",("64_1675_52","arms","plus","work",0),float("nan")),
            ("present-transit",("64_1681_-71","readings","bias_101","incoming",1),50000.),
            ("present-deflection",("stability","checks","side2","rayleigh"),0.),
            ("present-internal",("64_1689_-74","readings","common1","left",0),float("nan")),
            ("present-veto",("128_1709_72","readings","centre","early",0),float("nan")),
            ("present-guide",("64_0","readings","gradient1_100","momentum",0,1),500.),
            ("present-coast",("64_1686_-70","readings","fold100",0,0),1000.),
            ("present-coast",("128_1686_-70","readings","return99",0,2),1.),
            ("present-synthesis",("shape","channels","minus","weights",1),0.),
            ("present-synthesis",("128_1709_72","readings","signed",0,0,0),1200.),
            ("present-return",("64_843_55","sections","work",0),float("nan"))]
        for name,path,value in examples:
            data=deepcopy(self.lab.studies[name+".v1"].record)
            row=data["results"]
            for key in path[:-1]:
                row=row[key]
            row[path[-1]]=value
            with self.subTest(study=name):
                with self.assertRaises(ValueError):
                    cm.CHECKS[name](data)

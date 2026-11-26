# -*- coding: utf-8 -*-
"""Quick test: print tau scale factors for a few typical taus."""

from correction_reader import CorrectionSet

tau = CorrectionSet("POG/TAU/2016postVFP_UL/tau.json.gz")
print "Corrections in file:", tau.keys()
print ""

idsf = tau["DeepTau2017v2p1VSjet"]

print "DeepTau VSjet Medium SF (genuine tau, genmatch=5, VSe=VVLoose):"
print "  %6s %4s %8s %8s %8s" % ("pt", "dm", "nom", "up", "down")
for pt in [25.0, 35.0, 50.0, 80.0, 150.0]:
    for dm in [0, 1, 10]:
        nom = idsf.evaluate(pt, dm, 5, "Medium", "VVLoose", "nom", "pt")
        up = idsf.evaluate(pt, dm, 5, "Medium", "VVLoose", "up", "pt")
        dn = idsf.evaluate(pt, dm, 5, "Medium", "VVLoose", "down", "pt")
        print "  %6.0f %4d %8.3f %8.3f %8.3f" % (pt, dm, nom, up, dn)

print ""
print "Same tau but a jet fake (genmatch=0) -> SF should be 1:"
print "  ", idsf.evaluate(35.0, 1, 0, "Medium", "VVLoose", "nom", "pt")

# -*- coding: utf-8 -*-
from __future__ import print_function
import uproot
import numpy as np

FILE = "/data/bmc/D20B2931-4C27-FF4E-B640-3404DFD65150.root"
HLT = "HLT_IsoMu19_eta2p1_LooseIsoPFTau20"

f = uproot.open(FILE)
print(f.keys())

tree = f["Events"]

# ---------------------------------------------------------------
# 1. Bit definitions stored in the file itself
# ---------------------------------------------------------------
print("\n=== TrigObj_filterBits title ===")
title = tree["TrigObj_filterBits"].title
if isinstance(title, bytes) and not isinstance(title, str):
    title = title.decode("utf-8")
print(title)

print("\n=== TrigObj_id title ===")
t2 = tree["TrigObj_id"].title
if isinstance(t2, bytes) and not isinstance(t2, str):
    t2 = t2.decode("utf-8")
print(t2)

# ---------------------------------------------------------------
# 2. Read a subset of events
# ---------------------------------------------------------------
branches = [
    HLT,
    "TrigObj_id", "TrigObj_filterBits", "TrigObj_eta", "TrigObj_phi",
    "Muon_pt", "Muon_eta", "Muon_mediumId", "Muon_pfRelIso04_all",
    "Tau_pt", "Tau_eta", "Tau_decayMode",
    "Tau_idDeepTau2017v2p1VSe",
    "Tau_idDeepTau2017v2p1VSmu",
    "Tau_idDeepTau2017v2p1VSjet",
]
br = tree.arrays(branches, entrystop=300000, namedecode="utf-8")

fired = br[HLT].astype(bool)
print("\nEvents read:", len(fired))
print("HLT fired  :", int(fired.sum()))

# ---------------------------------------------------------------
# 3. Which filter bits are set, for events where the path fired
# ---------------------------------------------------------------
ids_f = br["TrigObj_id"][fired]
fb_f = br["TrigObj_filterBits"][fired]

for oid, name in [(13, "muon"), (15, "tau")]:
    fb = fb_f[abs(ids_f) == oid].flatten()
    print("\n=== %s trigger objects (|id|=%d) in fired events: %d ===" %
          (name, oid, len(fb)))
    for b in range(16):
        n = int(((fb >> b) & 1).sum())
        print("  bit %2d : %d" % (b, n))

# ---------------------------------------------------------------
# 4. Are the tau ID branches cumulative bitmasks?
# ---------------------------------------------------------------
for k in ["Tau_idDeepTau2017v2p1VSe",
          "Tau_idDeepTau2017v2p1VSmu",
          "Tau_idDeepTau2017v2p1VSjet"]:
    print("\n%s unique values:" % k, np.unique(br[k].flatten()))

print("\nTau decayMode unique:", np.unique(br["Tau_decayMode"].flatten()))

# ---------------------------------------------------------------
# 5. Object counts in HLT-fired events
# ---------------------------------------------------------------
mu_ok = ((br["Muon_pt"] > 20) & (abs(br["Muon_eta"]) < 2.1) &
         br["Muon_mediumId"] & (br["Muon_pfRelIso04_all"] < 0.15))
tau_ok = ((br["Tau_pt"] > 20) & (abs(br["Tau_eta"]) < 2.3) &
          (br["Tau_idDeepTau2017v2p1VSjet"] >= 16) &
          (br["Tau_idDeepTau2017v2p1VSe"] >= 1) &
          (br["Tau_idDeepTau2017v2p1VSmu"] >= 8))

print("\nAmong HLT-fired events:")
print("  >=1 good muon :", int(mu_ok[fired].any().sum()))
print("  >=1 good tau  :", int(tau_ok[fired].any().sum()))
print("  both          :", int((mu_ok[fired].any() & tau_ok[fired].any()).sum()))

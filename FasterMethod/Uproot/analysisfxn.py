# -*- coding: utf-8 -*-
"""
Z -> tau tau, mu-tauh channel -- Stage 1 analysis
Python 2.7 + uproot3 + awkward 0.9 + ROOT

Implemented:
  - MET filters, PV_npvsGood >= 1
  - b-jet veto, extra-electron veto
  - muon selection, Mu19 + Tau20 cross trigger, mu/tau trigger-object matching
  - tau selection, opposite sign, DeltaR(mu,tau) > 0.5, tau pT > 32 GeV
  - one mu-tau pair per event (highest DeepTau VSjet raw score)
  - visible mass
  - MC normalisation (genEventSumw) + pileup reweighting (Pileup_nTrueInt)
NOT applied: mT < 50 GeV
"""

import json
import ROOT
import uproot
import awkward as ak
import numpy as np

# =====================================================================
# TUNABLE CUTS
# =====================================================================
MU_PT_MIN = 20.0       # muon leg of HLT_IsoMu19_eta2p1_LooseIsoPFTau20
TAU_PT_MIN = 32.0
DZETA_ALPHA = 0.85     # D_zeta = p_zeta^miss - DZETA_ALPHA * p_zeta^vis  (CMS H->tautau convention)      # consider ~25 GeV: trigger tau leg is 20 GeV
DEEPCSV_MEDIUM = 0.5847  # UL2016 postVFP medium WP (Run H + Summer20UL16 MC)

# =====================================================================
# PILEUP
# =====================================================================
PU_DIR = "/code/CMSSW_10_6_30/src/PhysicsTools/NanoAODTools/python/postprocessing/data/pileup/"
PU_MC_FILE = "pileup_mc_DY_UL16.root"   # built from the DY UL16 sample (make_mc_pileup.py)
PU_DATA_FILE = PU_DIR + "PileupData_GoldenJSON_Full2016.root"

pu_mc_file = ROOT.TFile.Open(PU_MC_FILE)
pu_data_file = ROOT.TFile.Open(PU_DATA_FILE)
if not pu_mc_file or pu_mc_file.IsZombie():
    raise IOError("Could not open MC pileup file: %s" % PU_MC_FILE)
if not pu_data_file or pu_data_file.IsZombie():
    raise IOError("Could not open DATA pileup file: %s" % PU_DATA_FILE)

pu_mc_hist = pu_mc_file.Get("pu_mc")
pu_data_hist = pu_data_file.Get("pileup")
if not pu_mc_hist:
    raise RuntimeError("Could not find histogram 'pu_mc' in %s" % PU_MC_FILE)
if not pu_data_hist:
    raise RuntimeError("Could not find histogram 'pileup' in %s" % PU_DATA_FILE)

# FIX: normalise both profiles to unit area, otherwise data/MC bin ratio
# is off by (total data PU entries)/(total MC PU entries) -- a huge factor.
pu_mc_hist.SetDirectory(0)
pu_data_hist.SetDirectory(0)
pu_mc_hist.Scale(1.0 / pu_mc_hist.Integral())
pu_data_hist.Scale(1.0 / pu_data_hist.Integral())
if pu_mc_hist.GetNbinsX() != pu_data_hist.GetNbinsX():
    print "WARNING: PU data/MC histograms have different binning (%d vs %d bins)" % (
        pu_data_hist.GetNbinsX(), pu_mc_hist.GetNbinsX())


def get_pu_weight(ntrue):
    """PU weight = P_data(nTrueInt) / P_MC(nTrueInt)"""
    try:
        ntrue = float(ntrue)
    except Exception:
        return 1.0
    if ntrue < 0:
        return 1.0
    mc_value = pu_mc_hist.GetBinContent(pu_mc_hist.FindBin(ntrue))
    data_value = pu_data_hist.GetBinContent(pu_data_hist.FindBin(ntrue))
    if mc_value <= 0:
        return 1.0
    return data_value / mc_value


# =====================================================================
# SCALE FACTORS (official CMS POG JSON files, read with correction_reader.py)
# =====================================================================
from correction_reader import CorrectionSet

_tau_cset = CorrectionSet("POG/TAU/2016postVFP_UL/tau.json.gz")
_muo_cset = CorrectionSet("POG/MUO/2016postVFP_UL/muon_Z.json.gz")
SF_TAU_ID = _tau_cset["DeepTau2017v2p1VSjet"]
SF_MU_ID = _muo_cset["NUM_MediumID_DEN_TrackerMuons"]
SF_MU_ISO = _muo_cset["NUM_TightRelIso_DEN_MediumID"]
TAU_ES = _tau_cset["tau_energy_scale"]

TAU_VSJET_WP = "Medium"     # must match Tau_idDeepTau2017v2p1VSjet >= 16
TAU_VSE_WP = "VVLoose"      # must match Tau_idDeepTau2017v2p1VSe  >= 2


def get_sf(mu_pt, mu_eta, tau_pt, tau_dm, tau_genmatch):
    """Product of tau ID, muon ID and muon isolation scale factors for one event."""
    sf_tau = SF_TAU_ID.evaluate(float(tau_pt), int(tau_dm), int(tau_genmatch),
                                TAU_VSJET_WP, TAU_VSE_WP, "nom", "pt")
    sf_mid = SF_MU_ID.evaluate(float(mu_eta), float(mu_pt), "nominal")
    sf_miso = SF_MU_ISO.evaluate(float(mu_eta), float(mu_pt), "nominal")
    return sf_tau * sf_mid * sf_miso


def apply_tau_es(pt, eta, dm, gen):
    """
    MC only: scale every tau candidate's pT by the official tau energy scale.
    Inputs are jagged arrays (one list of taus per event); returns corrected pT (jagged).
    Genuine taus (gen=5) get the TES; e/mu->tau fakes get their own small shift;
    jet fakes (gen=0) get 1.0.
    """
    counts = pt.counts
    pt_f = pt.flatten()
    eta_f = eta.flatten()
    dm_f = dm.flatten()
    gen_f = gen.flatten()
    scale = np.ones(len(pt_f))
    n_fail = 0
    for i in range(len(pt_f)):
        try:
            scale[i] = TAU_ES.evaluate(float(pt_f[i]), float(eta_f[i]), int(dm_f[i]),
                                       int(gen_f[i]), "DeepTau2017v2p1", "nom")
        except Exception:
            n_fail += 1          # outside the correction's range -> leave unscaled
    if n_fail:
        print "  tau ES: %d of %d taus outside correction range (left unscaled)" % (n_fail, len(pt_f))
    if len(scale):
        print "  tau ES: mean scale for genuine taus = %.4f" % (
            scale[gen_f == 5].mean() if (gen_f == 5).any() else 1.0)
    return ak.JaggedArray.fromcounts(counts, pt_f * scale)


# =====================================================================
# DATASET-WIDE SUM OF GENERATOR WEIGHTS
# =====================================================================
def get_total_gen_event_sumw(file_list):
    total = 0.0
    for fp in file_list:
        total += uproot.open(fp)["Runs"].array("genEventSumw").sum()
    return total


# =====================================================================
# HELPERS
# =====================================================================
def dR(eta1, phi1, eta2, phi2):
    deta = eta1 - eta2
    dphi = np.arctan2(np.sin(phi1 - phi2), np.cos(phi1 - phi2))
    return np.sqrt(deta ** 2 + dphi ** 2)


_lumi_cache = {}


def load_lumi_json(path):
    """Golden JSON -> {run: [[ls_lo, ls_hi], ...]} (cached)."""
    if path not in _lumi_cache:
        with open(path) as f:
            _lumi_cache[path] = dict((int(r), v) for r, v in json.load(f).items())
    return _lumi_cache[path]


def lumi_mask(runs, lumis, golden):
    """Boolean mask: True if (run, lumi) is certified in the golden JSON."""
    runs = np.asarray(runs)
    lumis = np.asarray(lumis)
    mask = np.zeros(len(runs), dtype=bool)
    for r in np.unique(runs):
        ranges = golden.get(int(r))
        if not ranges:
            continue
        sel = runs == r
        ls = lumis[sel]
        ok = np.zeros(len(ls), dtype=bool)
        for lo, hi in ranges:
            ok |= (ls >= lo) & (ls <= hi)
        mask[sel] = ok
    return mask


def empty_hist(hist_name, var="mvis"):
    ROOT.gDirectory.cd("PyROOT:/")
    if var == "dzeta":
        return ROOT.TH1F(hist_name, "D_zeta;D_{#zeta} [GeV];Events", 50, -150.0, 100.0)
    return ROOT.TH1F(hist_name, "Visible Mass;M_{vis}(#mu,#tau_{h}) [GeV];Events",
                     100, 0.0, 150.0)


# =====================================================================
# MAIN ANALYSIS FUNCTION
# =====================================================================
def Analysis_up(filePath, hist_name="hMvis_vec", is_mc=False,
                xsec=None, luminosity=None, genEventSumw=None,
                lumi_json=None, split_genmatch=False, var="mvis", ntuple=False):
    """
    Data:  Analysis_up(fp, hist_name, lumi_json=GOLDEN_JSON)        -> TH1F
    MC:    Analysis_up(fp, hist_name, is_mc=True, xsec=..., luminosity=...,
                       genEventSumw=...)                              -> TH1F
    MC with split_genmatch=True                                       -> (h_genuine_tau, h_other)
           h_genuine_tau: selected tau has Tau_genPartFlav == 5 (real tau_h, e.g. Z->tautau)
           h_other:       everything else (Z->mumu with mu->tau_h fake, jet fakes, ...)
    """

    tree = uproot.open(filePath)["Events"]

    branches = [
        # Muon
        "Muon_pt", "Muon_eta", "Muon_phi", "Muon_charge",
        "Muon_dz", "Muon_dxy", "Muon_mediumId", "Muon_pfRelIso04_all",
        # MET
        "MET_pt", "MET_phi",
        # Jets
        "Jet_pt", "Jet_eta", "Jet_phi", "Jet_btagDeepB",
        # Electrons
        "Electron_pt", "Electron_eta", "Electron_phi", "Electron_dxy", "Electron_dz",
        "Electron_mvaFall17V2noIso_WP90", "Electron_convVeto", "Electron_lostHits",
        "Electron_pfRelIso03_all",
        # Tau
        "Tau_pt", "Tau_eta", "Tau_phi", "Tau_charge", "Tau_dz",
        "Tau_idDeepTau2017v2p1VSe", "Tau_idDeepTau2017v2p1VSmu", "Tau_idDeepTau2017v2p1VSjet",
        "Tau_decayMode", "Tau_rawDeepTau2017v2p1VSjet",
        # PV + event ID
        "PV_npvsGood", "run", "luminosityBlock", "event",
        # MET filters
        "Flag_goodVertices", "Flag_globalSuperTightHalo2016Filter",
        "Flag_HBHENoiseFilter", "Flag_HBHENoiseIsoFilter",
        "Flag_EcalDeadCellTriggerPrimitiveFilter", "Flag_BadPFMuonFilter",
        "Flag_eeBadScFilter",   # Flag_ecalBadCalibFilter removed: not recommended for 2016
        # HLT: only the Mu19 + Tau20 cross trigger
        "HLT_IsoMu19_eta2p1_LooseIsoPFTau20",
        # Trigger objects
        "TrigObj_id", "TrigObj_eta", "TrigObj_phi", "TrigObj_filterBits",
    ]
    if is_mc:
        branches += ["genWeight", "Pileup_nTrueInt", "Tau_genPartFlav"]

    if is_mc and (genEventSumw is None or xsec is None or luminosity is None):
        raise ValueError("is_mc=True needs xsec, luminosity and genEventSumw.")

    br = tree.arrays(branches, namedecode="utf-8")
    print "Total events:", len(br["MET_pt"])

    def event_filter(mask):
        for key in br:
            br[key] = br[key][mask]

    # ----------------------------------------------------------------
    # 0. GOLDEN JSON (data only)
    # ----------------------------------------------------------------
    if not is_mc:
        if lumi_json is None:
            print "WARNING: no golden JSON given -- uncertified lumisections are kept!"
        else:
            event_filter(lumi_mask(br["run"], br["luminosityBlock"], load_lumi_json(lumi_json)))
            print "After golden JSON:", len(br["MET_pt"])

    # ----------------------------------------------------------------
    # 1. MET FILTERS
    # ----------------------------------------------------------------
    met_mask = (br["Flag_goodVertices"] & br["Flag_globalSuperTightHalo2016Filter"] &
                br["Flag_HBHENoiseFilter"] & br["Flag_HBHENoiseIsoFilter"] &
                br["Flag_EcalDeadCellTriggerPrimitiveFilter"] & br["Flag_BadPFMuonFilter"] &
                br["Flag_eeBadScFilter"])
    event_filter(met_mask)
    print "After MET filters:", len(br["MET_pt"])

    # ----------------------------------------------------------------
    # 2. PRIMARY VERTEX
    # ----------------------------------------------------------------
    event_filter(br["PV_npvsGood"] >= 1)
    print "After PV requirement:", len(br["MET_pt"])

    # ----------------------------------------------------------------
    # 3. B-JET VETO
    # ----------------------------------------------------------------
    jets_good = (br["Jet_pt"] > 20) & (abs(br["Jet_eta"]) < 2.4)
    bjet_present = (br["Jet_btagDeepB"][jets_good] > DEEPCSV_MEDIUM).any()
    event_filter(~bjet_present)
    print "After b-jet veto:", len(br["MET_pt"])

    # ----------------------------------------------------------------
    # 4. EXTRA-ELECTRON VETO
    # ----------------------------------------------------------------
    tau_good_veto = (br["Tau_pt"] > 20) & (abs(br["Tau_eta"]) < 2.3)
    ele_good = ((br["Electron_pt"] >= 10) & (abs(br["Electron_eta"]) <= 2.5) &
                (abs(br["Electron_dz"]) <= 0.2) & (abs(br["Electron_dxy"]) <= 0.045) &
                (br["Electron_mvaFall17V2noIso_WP90"] == True) &
                (br["Electron_convVeto"] == True) & (br["Electron_lostHits"] <= 1) &
                (br["Electron_pfRelIso03_all"] < 0.15))

    ele_sel = ak.JaggedArray.zip(eta=br["Electron_eta"][ele_good], phi=br["Electron_phi"][ele_good])
    tau_sel_veto = ak.JaggedArray.zip(eta=br["Tau_eta"][tau_good_veto], phi=br["Tau_phi"][tau_good_veto])
    pairs_et = ele_sel.cross(tau_sel_veto, nested=True)
    e_et, t_et = pairs_et.i0, pairs_et.i1

    ele_tau_dr = dR(e_et["eta"], e_et["phi"], t_et["eta"], t_et["phi"])
    veto_ele = (ele_tau_dr > 0.5).all().any()
    event_filter(~veto_ele)
    print "After extra-electron veto:", len(br["MET_pt"])

    # ----------------------------------------------------------------
    # 4b. EXTRA-MUON VETO (NEW): reject events with > 1 loose muon
    #     -> suppresses Z->mumu where the 2nd muon fakes a tau_h
    # ----------------------------------------------------------------
    mu_loose = ((br["Muon_pt"] > 10) & (abs(br["Muon_eta"]) < 2.4) &
                (abs(br["Muon_dz"]) < 0.2) & (abs(br["Muon_dxy"]) < 0.045) &
                (br["Muon_mediumId"] == True) & (br["Muon_pfRelIso04_all"] < 0.3))
    event_filter(br["Muon_pt"][mu_loose].counts <= 1)
    print "After extra-muon veto:", len(br["MET_pt"])

    # ----------------------------------------------------------------
    # 5. MUON OFFLINE SELECTION
    # ----------------------------------------------------------------
    muon_strict = ((br["Muon_pt"] > 10) & (abs(br["Muon_eta"]) < 2.4) &
                   (abs(br["Muon_dz"]) < 0.2) & (abs(br["Muon_dxy"]) < 0.045) &
                   (br["Muon_mediumId"] == True) & (br["Muon_pfRelIso04_all"] < 0.15))

    # ----------------------------------------------------------------
    # 6. HLT
    # ----------------------------------------------------------------
    hlt_mu19tau = br["HLT_IsoMu19_eta2p1_LooseIsoPFTau20"]

    # ----------------------------------------------------------------
    # 7. MUON <-> TRIGGER OBJECT MATCHING
    # ----------------------------------------------------------------
    mu = ak.JaggedArray.zip(pt=br["Muon_pt"], eta=br["Muon_eta"],
                            phi=br["Muon_phi"], charge=br["Muon_charge"])
    trig_mu_mask = abs(br["TrigObj_id"]) == 13
    trig_mu = ak.JaggedArray.zip(eta=br["TrigObj_eta"][trig_mu_mask],
                                 phi=br["TrigObj_phi"][trig_mu_mask],
                                 filterBits=br["TrigObj_filterBits"][trig_mu_mask])
    pairs_mu = mu.cross(trig_mu, nested=True)
    m_mu, t_mu = pairs_mu.i0, pairs_mu.i1

    dr_ok = dR(m_mu["eta"], m_mu["phi"], t_mu["eta"], t_mu["phi"]) < 0.5

    # Muon filterBits: bit 1 (2) = Iso, bit 2 (4) = OverlapFilter PFTau -> need both (6)
    filter_mu19tau = (t_mu["filterBits"] & 6) == 6

    mu19_kin = (m_mu["pt"] > MU_PT_MIN) & (abs(m_mu["eta"]) < 2.1)

    match_mu19 = dr_ok & filter_mu19tau & mu19_kin & hlt_mu19tau
    mu19_matched = match_mu19.any()

    # ----------------------------------------------------------------
    # 8. TAU BASE SELECTION
    # ----------------------------------------------------------------
    tau_base = ((abs(br["Tau_eta"]) < 2.3) & (abs(br["Tau_dz"]) < 0.2) &
                (br["Tau_idDeepTau2017v2p1VSe"] >= 2) &   # VVLoose
                (br["Tau_idDeepTau2017v2p1VSmu"] >= 8) &
                (br["Tau_idDeepTau2017v2p1VSjet"] >= 16) &
                ((br["Tau_decayMode"] == 0) | (br["Tau_decayMode"] == 1) |
                 (br["Tau_decayMode"] == 10)))

    tau_gen = br["Tau_genPartFlav"][tau_base] if is_mc else br["Tau_decayMode"][tau_base] * 0
    tau_pt_sel = br["Tau_pt"][tau_base]
    if is_mc:
        # tau energy scale correction BEFORE any tau pT cut
        tau_pt_sel = apply_tau_es(tau_pt_sel, br["Tau_eta"][tau_base],
                                  br["Tau_decayMode"][tau_base], tau_gen)
    tau_cands = ak.JaggedArray.zip(pt=tau_pt_sel, eta=br["Tau_eta"][tau_base],
                                   phi=br["Tau_phi"][tau_base], charge=br["Tau_charge"][tau_base],
                                   djet=br["Tau_rawDeepTau2017v2p1VSjet"][tau_base],
                                   dm=br["Tau_decayMode"][tau_base],
                                   gen=tau_gen)

    # ----------------------------------------------------------------
    # 9. TAU <-> TRIGGER OBJECT MATCHING
    # ----------------------------------------------------------------
    trig_tau_mask = abs(br["TrigObj_id"]) == 15
    trig_tau = ak.JaggedArray.zip(eta=br["TrigObj_eta"][trig_tau_mask],
                                  phi=br["TrigObj_phi"][trig_tau_mask],
                                  filterBits=br["TrigObj_filterBits"][trig_tau_mask])
    pairs_tau = tau_cands.cross(trig_tau, nested=True)
    ta, tt = pairs_tau.i0, pairs_tau.i1

    # Tau filterBits: bit 0 (1) = LooseIso, bit 5 (32) = OverlapFilter IsoMu -> need both (33)
    filter_tau20 = (tt["filterBits"] & 33) == 33

    tau_trig_matched = ((dR(ta["eta"], ta["phi"], tt["eta"], tt["phi"]) < 0.5) &
                        filter_tau20).any()

    # ----------------------------------------------------------------
    # 10-11. SELECTED MUON / TAU OBJECTS
    # ----------------------------------------------------------------
    mu_selected = ak.JaggedArray.zip(pt=br["Muon_pt"], eta=br["Muon_eta"],
                                     phi=br["Muon_phi"], charge=br["Muon_charge"],
                                     valid=(muon_strict & mu19_matched & hlt_mu19tau),
                                     mu19=mu19_matched)

    tau_selected = ak.JaggedArray.zip(pt=tau_cands["pt"], eta=tau_cands["eta"],
                                      phi=tau_cands["phi"], charge=tau_cands["charge"],
                                      djet=tau_cands["djet"], gen=tau_cands["gen"], dm=tau_cands["dm"],
                                      trigmatched=tau_trig_matched)

    # ----------------------------------------------------------------
    # 12-17. MU x TAU PAIRING + PAIR CUTS
    # ----------------------------------------------------------------
    pairs = mu_selected.cross(tau_selected)
    pmu, ptau = pairs.i0, pairs.i1

    pair_dr = dR(pmu["eta"], pmu["phi"], ptau["eta"], ptau["phi"]) > 0.5
    opposite_sign = (pmu["charge"] * ptau["charge"]) < 0
    tau_pt_ok = pmu["mu19"] & (ptau["pt"] > TAU_PT_MIN)
    tau_trigger_ok = pmu["mu19"] & ptau["trigmatched"]

    if ntuple:
        # ntuple mode keeps opposite-sign AND same-sign pairs (charge product saved per event)
        valid = pmu["valid"] & pair_dr & tau_pt_ok & tau_trigger_ok
    else:
        valid = pmu["valid"] & pair_dr & opposite_sign & tau_pt_ok & tau_trigger_ok

    print "mu19_matched >=1:    ", mu19_matched.any().sum()
    print "tau_trig_matched >=1:", tau_trig_matched.any().sum()
    print "valid pairs >=1:     ", valid.any().sum()

    valid_pair_mu = pmu[valid]
    valid_pair_tau = ptau[valid]

    # ----------------------------------------------------------------
    # 18-20. KEEP EVENTS WITH >= 1 VALID PAIR
    # ----------------------------------------------------------------
    has_pair = valid_pair_tau.counts > 0
    if not has_pair.any():
        print "No valid mu-tau pairs found in this file."
        if ntuple:
            return None
        if split_genmatch:
            return empty_hist(hist_name + "_genuine", var), empty_hist(hist_name + "_other", var)
        return empty_hist(hist_name, var)

    valid_pair_mu = valid_pair_mu[has_pair]
    valid_pair_tau = valid_pair_tau[has_pair]

    # ----------------------------------------------------------------
    # 21-23. BEST PAIR (highest DeepTau VSjet raw score)
    # ----------------------------------------------------------------
    best = valid_pair_tau["djet"].argmax()

    mu_pt = valid_pair_mu["pt"][best]
    mu_eta = valid_pair_mu["eta"][best]
    mu_phi = valid_pair_mu["phi"][best]

    tau_pt = valid_pair_tau["pt"][best]
    tau_eta = valid_pair_tau["eta"][best]
    tau_phi = valid_pair_tau["phi"][best]
    tau_gen_best = valid_pair_tau["gen"][best].flatten()   # one value per event
    tau_dm_best = valid_pair_tau["dm"][best].flatten()
    mu_q_best = valid_pair_mu["charge"][best].flatten()
    tau_q_best = valid_pair_tau["charge"][best].flatten()

    # ----------------------------------------------------------------
    # 24. MET FOR SURVIVING EVENTS
    # ----------------------------------------------------------------
    selected_met_pt = br["MET_pt"][has_pair]
    selected_met_phi = br["MET_phi"][has_pair]

    # ----------------------------------------------------------------
    # 25. VISIBLE MASS
    # ----------------------------------------------------------------
    deta = mu_eta - tau_eta
    dphi = np.arctan2(np.sin(mu_phi - tau_phi), np.cos(mu_phi - tau_phi))
    mvis = np.sqrt(2.0 * mu_pt * tau_pt * (np.cosh(deta) - np.cos(dphi)))

    # ----------------------------------------------------------------
    # 25b. D_zeta = p_zeta^miss - alpha * p_zeta^vis
    #      zeta = bisector of the mu and tau_h directions in the transverse plane
    # ----------------------------------------------------------------
    mpt, mph = mu_pt.flatten(), mu_phi.flatten()
    tpt, tph = tau_pt.flatten(), tau_phi.flatten()
    zx = np.cos(mph) + np.cos(tph)
    zy = np.sin(mph) + np.sin(tph)
    zn = np.sqrt(zx ** 2 + zy ** 2)
    zn[zn == 0] = 1.0
    zx, zy = zx / zn, zy / zn
    pzeta_vis = (mpt * np.cos(mph) + tpt * np.cos(tph)) * zx + \
                (mpt * np.sin(mph) + tpt * np.sin(tph)) * zy
    pzeta_miss = selected_met_pt * np.cos(selected_met_phi) * zx + \
                 selected_met_pt * np.sin(selected_met_phi) * zy
    dzeta = pzeta_miss - DZETA_ALPHA * pzeta_vis

    # ----------------------------------------------------------------
    # 26. MC EVENT WEIGHTS
    # ----------------------------------------------------------------
    if is_mc:
        gen_weight = br["genWeight"][has_pair]
        pu_ntrue = br["Pileup_nTrueInt"][has_pair]
        normalization = xsec * luminosity / float(genEventSumw)
        mu_pt_w = mu_pt.flatten()
        mu_eta_w = mu_eta.flatten()
        tau_pt_w = tau_pt.flatten()
        weights = np.asarray([gen_weight[i] * normalization * get_pu_weight(pu_ntrue[i]) *
                              get_sf(mu_pt_w[i], mu_eta_w[i], tau_pt_w[i],
                                     tau_dm_best[i], tau_gen_best[i])
                              for i in range(len(mvis))])
    else:
        weights = np.ones(len(mvis))

    # ----------------------------------------------------------------
    # 26b. TRANSVERSE MASS CUT: mT(mu, MET) < 50 GeV  (suppresses W+jets)
    # ----------------------------------------------------------------
    MT_MAX = 50.0
    mu_pt_f = mu_pt.flatten()
    mu_phi_f = mu_phi.flatten()
    dphi_met = np.arctan2(np.sin(mu_phi_f - selected_met_phi),
                          np.cos(mu_phi_f - selected_met_phi))
    mt = np.sqrt(2.0 * mu_pt_f * selected_met_pt * (1.0 - np.cos(dphi_met)))
    mt_ok = mt < MT_MAX

    # ----------------------------------------------------------------
    # NTUPLE MODE: no mT cut, no OS cut -> save one row per selected event
    # ----------------------------------------------------------------
    if ntuple:
        # jets: pT > 30, |eta| < 4.7, Delta R > 0.5 from the selected muon and tau
        jpt = br["Jet_pt"][has_pair]
        jeta = br["Jet_eta"][has_pair]
        jphi = br["Jet_phi"][has_pair]
        m_eta, m_phi = mu_eta.flatten(), mu_phi.flatten()
        t_eta, t_phi = tau_eta.flatten(), tau_phi.flatten()
        n = len(mvis)
        njets = np.zeros(n, dtype=np.int32)
        jet1_pt = np.zeros(n)
        for i in range(n):
            pts, etas, phis = np.asarray(jpt[i]), np.asarray(jeta[i]), np.asarray(jphi[i])
            ok = (pts > 30) & (np.abs(etas) < 4.7) & \
                 (dR(etas, phis, m_eta[i], m_phi[i]) > 0.5) & \
                 (dR(etas, phis, t_eta[i], t_phi[i]) > 0.5)
            njets[i] = ok.sum()
            jet1_pt[i] = pts[ok].max() if ok.any() else 0.0

        out = {
            "mu_pt": mu_pt.flatten(), "mu_eta": m_eta, "mu_phi": m_phi, "mu_q": mu_q_best,
            "tau_pt": tau_pt.flatten(), "tau_eta": t_eta, "tau_phi": t_phi, "tau_q": tau_q_best,
            "tau_dm": tau_dm_best, "tau_gen": tau_gen_best,
            "met": np.asarray(selected_met_pt), "met_phi": np.asarray(selected_met_phi),
            "mt": mt, "mvis": mvis.flatten(), "dzeta": dzeta,
            "pzeta_miss": pzeta_miss, "pzeta_vis": pzeta_vis,
            "njets": njets, "jet1_pt": jet1_pt,
            "os": (mu_q_best * tau_q_best < 0),
            "weight": weights,
        }
        print "Ntuple rows (OS+SS, all mT): %d   OS & mT<50: %d" % (
            n, int(((mu_q_best * tau_q_best < 0) & mt_ok).sum()))
        return dict((k, np.asarray(v)) for k, v in out.items())

    mvis = mvis.flatten()[mt_ok]
    dzeta = dzeta[mt_ok]
    weights = weights[mt_ok]
    tau_gen_best = tau_gen_best[mt_ok]
    print "After mT < %.0f GeV: %d events" % (MT_MAX, len(mvis))

    # ----------------------------------------------------------------
    # 27-28. HISTOGRAM(S)
    # ----------------------------------------------------------------
    print "Stage 1 selected events:", len(mvis)
    print "Sum of weights: %.2f" % weights.sum()

    values = dzeta if var == "dzeta" else mvis

    if not split_genmatch:
        hMvis = empty_hist(hist_name, var)
        for i in range(len(values)):
            hMvis.Fill(values[i], weights[i])
        return hMvis

    h_gen = empty_hist(hist_name + "_genuine", var)
    h_oth = empty_hist(hist_name + "_other", var)
    for i in range(len(values)):
        if tau_gen_best[i] == 5:
            h_gen.Fill(values[i], weights[i])
        else:
            h_oth.Fill(values[i], weights[i])
    print "  genuine tau_h: %.2f   other: %.2f" % (h_gen.Integral(), h_oth.Integral())
    return h_gen, h_oth

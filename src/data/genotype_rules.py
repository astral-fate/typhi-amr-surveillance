"""Single source of the genotype rules used in the main analysis (mirrors 02_process_pd.py).

`markers(tokens)` takes AMRFinderPlus element symbols (method suffixes such as =POINT removed)
and returns the boolean resistance markers. Pilot and ablation scripts import this so every
dataset is scored with identical definitions.
"""
import re

QRDR = re.compile(r"^(gyrA_(S83|D87)|parC_(S80|E84)|gyrB_S464)[A-Z]$")


def markers(t):
    t = [x.split("=")[0] for x in t if x]
    qrdr = [x for x in t if QRDR.match(x)]
    qnr = [x for x in t if x.startswith("qnr")]
    chl = any(x.startswith(("catA", "catB", "cmlA", "floR")) for x in t)
    amp = any(x.startswith(("blaTEM", "blaOXA", "blaSHV", "blaCTX-M", "blaCMY", "blaDHA")) for x in t)
    tmp = any(x.startswith("dfrA") for x in t)
    sul = any(x.startswith("sul") for x in t)
    esbl = any(x.startswith(("blaCTX-M", "blaCMY", "blaDHA")) or x in {"blaSHV-12", "blaOXA-10"} for x in t)
    carb = any(x.startswith(("blaNDM", "blaKPC", "blaOXA-48", "blaOXA-181", "blaVIM", "blaIMP")) for x in t)
    azi = any(x.startswith(("acrB_R717", "mph(A)", "erm(B)")) for x in t)
    mdr = chl and amp and tmp and sul
    cip_r = len(qrdr) >= 3 or (bool(qnr) and len(qrdr) >= 1)
    return dict(MDR=mdr, CipNS=(len(qrdr) + bool(qnr)) >= 1, CipR=cip_r, ESBL=esbl,
                XDR=mdr and cip_r and esbl, AziR=azi, Carbapenemase=carb,
                _qrdr=qrdr, _qnr=qnr, _chl=chl, _amp=amp, _tmp=tmp, _sul=sul)

import sys, numpy as np
from tenpy.models.spins import SpinChain
from tenpy.algorithms import dmrg
from tenpy.networks.mps import MPS
from tenpy.linalg import np_conserved as npc
import os
from pathlib import Path

D = Path(os.environ.get("BRVB_RESULTS_DIR", "results"))
D.mkdir(parents=True, exist_ok=True)
if len(sys.argv) != 3:
    raise SystemExit("usage: infinite.py S chi")
S = float(sys.argv[1])
chi = int(sys.argv[2])
L = 4
if S not in (0.5, 1, 1.5, 2) or chi < 128:
    raise SystemExit("use S = 0.5, 1, 1.5 or 2 and chi >= 128")
model = SpinChain(
    dict(S=S, L=L, bc_MPS="infinite", conserve="Sz", Jx=1.0, Jy=1.0, Jz=1.0)
)
psi = MPS.from_product_state(
    model.lat.mps_sites(), ["up", "down"] * 2, bc="infinite", unit_cell_width=L
)
opt = dict(
    mixer=True,
    chi_list={0: 16, 5: 32, 10: 64, 16: 128, 28: chi},
    trunc_params=dict(chi_max=chi, svd_min=1.0e-11),
    max_sweeps=96,
    max_E_err=1e-10,
    max_S_err=1e-7,
    N_sweeps_check=4,
)
res = dmrg.run(psi, model, opt)
print(res["E"], res["sweep_statistics"]["E"], psi.chi, flush=True)
psi.canonical_form()
r = np.arange(513 if S == 2 else 129)


def corr(a, b, **kw):
    return np.mean(
        [
            psi.correlation_function(a, b, sites1=[i], sites2=r + i, **kw)[0]
            for i in [0, 1]
        ],
        axis=0,
    )


c = (corr("Sz", "Sz") + 0.5 * (corr("Sp", "Sm") + corr("Sm", "Sp"))).real
string = np.full(len(r), np.nan)
if S in (1, 2):
    op = npc.expm(1.0j * np.pi / S * psi.sites[0].get_op("Sz"))
    string = -corr("Sz", "Sz", opstr=op, str_on_first=False).real
string[0] = np.nan
print(psi.expectation_value("Sz"), psi.norm_test())
print(c[:6], c[-1], string[:5], string[-1], flush=True)
np.savetxt(
    D / f"IDMRG_{int(2*S)}_{chi}.csv",
    np.c_[r, c, string],
    delimiter=",",
    header="r,Cdot,O_string",
    comments="",
)

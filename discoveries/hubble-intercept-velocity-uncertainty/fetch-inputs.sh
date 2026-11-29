#!/usr/bin/env bash
set -euo pipefail
P='https://raw.githubusercontent.com/PantheonPlusSH0ES/DataRelease/c447f0fea703fcd0fff57de5000947b5ca81286b/Pantheon%2B_Data/4_DISTANCES_AND_COVAR'
H='https://raw.githubusercontent.com/StefCas789/H0DN/cc0a4b9f36e65470d514f254a3c5cffa463fbd94/data'
curl -fsSL "$P/Pantheon%2BSH0ES.dat" -o file-4
curl -fsSL "$P/Pantheon%2BSH0ES_STAT%2BSYS.cov" -o 'Pantheon%2BSH0ES_STAT%2BSYS.cov'
curl -fsSL "$P/Pantheon%2BSH0ES_STATONLY.cov" -o 'Pantheon%2BSH0ES_STATONLY.cov'
curl -fsSL "$H/sn1a_calib.dat" -o calib.dat
curl -fsSL https://arxiv.org/html/2509.09665v2 -o 2509.09665v2.html
curl -fsSL https://arxiv.org/html/2509.09665v3 -o 2509.09665v3.html
sha256sum -c <<'CHECK'
1cb0fc379ef066afdc2ffd1857681cc478024570d8a3eba284fb645775198cf8  file-4
abf806d966485e64afdb359c87bffc0ecc00d05eff0a31ced66f247385df0fdc  Pantheon%2BSH0ES_STAT%2BSYS.cov
9f177129a332735d3637affd20054080d5260815f3ca0809120c05b2c902297f  Pantheon%2BSH0ES_STATONLY.cov
653317c0763677bbc96cb15eed355e13c65e94078da93d317ddab86e9a399768  calib.dat
CHECK

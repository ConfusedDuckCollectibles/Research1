#!/bin/sh
set -eu
mkdir -p fits cal
base=https://heasarc.gsfc.nasa.gov/FTP/xmm/data/rev0/0763160201/PPS
for cam in M1S001 M2S002 PNS003; do
    for b in 2 3; do
        for k in IMAGE_ EXPMAP; do
            f="P0763160201${cam}${k}${b}000.FTZ"
            curl -fLsS "$base/$f" -o "fits/$f"
        done
    done
    for k in SRCARF SRSPEC; do
        f="P0763160201${cam}${k}0001.FTZ"
        curl -fLsS "$base/$f" -o "cal/$f"
    done
done
base=https://heasarc.gsfc.nasa.gov/FTP/xmm/data/CCF/extras/responses
for mos in m1 m2; do
    for patch in c w o; do
        f="${mos}_e16_im_pall_${patch}.rmf"
        curl -fLsS "$base/MOS/5eV/$f" -o "cal/$f"
    done
done
f=epn_e3_ff20_sdY9.rmf
curl -fLsS "$base/pipeline/$f" -o "cal/$f"
curl -fLsS 'https://data.nublado.org/gauntff/gauntff.dat' -o cal/gauntff.dat

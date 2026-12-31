#!/bin/bash
set -euo pipefail
here=$(cd "$(dirname "$0")"&&pwd)
g=$(cd "$here/../../../.."&&pwd)
work=$(mktemp -d)
echo "Numerical files kept in $work"
export RANK=1 H=.2 K=13 LIMIT=527 FRACTION=.92 GRID=134 FLEX=4.0
export COUNT=${COUNT:-38} MKL_NUM_THREADS=1
for d in contact taper;do
    mkdir "$work/$d"
    cd "$work/$d"
    if test "$d" = contact;then
        src="$g/angular/search"
        cp "$src"/f6999.npz start.npz
        export STEP=.44
        n=6950
    else
        src="$g/mean280/taper/total/search"
        cp "$src"/fifth/final.npz start.npz
        cp "$src"/edges.cc .
        export STEP=.51
        n=7020
    fi
    cp "$src"/{kt,opt,pk,solve}.py "$src"/profile.cc "$here"/{mix,impact}.py .
    ln -s "$g/angular/record/kr" kr
    patch -p1 < "$here/$d.patch"
    g++ -std=c++17 -O3 -march=native -ffast-math -fopenmp -fPIC -shared profile.cc -o p.so
    for m in a base;do
        mkdir "$m"
        if test "$m" = base;then
            export CONTROL=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
        else
            unset CONTROL
            export OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=3
            if [[ ${SINGLE:-0} == 1 ]];then
                export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
            fi
        fi
        echo "$d $m"
        python -uB mix.py start.npz "$n" "$m/s" > "$m/run.log"
        python -B impact.py "$m/s$((COUNT-1)).npz"
    done
done

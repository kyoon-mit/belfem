#!/bin/bash
set -e
source /opt/scls/gcc/share/scls/activate
mkdir -p /work/build && cd /work/build
cmake /work/src
make -j32

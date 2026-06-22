#!/bin/bash
set -e

cd "$(dirname "$0")"

blockMesh 2>&1 | tail -5
echo "=== blockMesh done ==="

snappyHexMesh -overwrite 2>&1 | tail -10
echo "=== snappyHexMesh done ==="

checkMesh -allTopology -allGeometry 2>&1 | tail -20
echo "=== checkMesh done ==="

rm -rf 0
cp -r 0.orig 0
echo "=== 0/ restored ==="

pimpleFoam 2>&1 | tail -30
echo "=== pimpleFoam done ==="

touch case.foam
echo "Created case.foam"

echo "=== ALL DONE ==="

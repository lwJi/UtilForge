#!/bin/bash

set -ex

export UTILFORGESPACE="$PWD"
export WORKSPACE="$PWD/../workspace"
mkdir -p "$WORKSPACE"
cd "$WORKSPACE"

# Check out Cactus
wget https://raw.githubusercontent.com/gridaphobe/CRL/master/GetComponents
chmod a+x GetComponents
./GetComponents --no-parallel --shallow "$UTILFORGESPACE/scripts/utilforge.th"

cd Cactus

# Create a link to the UtilForge repository
ln -s "$UTILFORGESPACE" repos
# Create links for the UtilForge thorns
mkdir -p arrangements/UtilForge
pushd arrangements/UtilForge
ln -s ../../repos/UtilForge/* .
popd

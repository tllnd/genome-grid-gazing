#!/bin/sh
set -eu
cd "$(dirname "$0")/../../.."
edition=fields
flags=-DFIELDS
if [ "${1-}" = --velocity ]; then
    edition=velocity
    flags="$flags -DVELOCITY"
elif [ "${1-}" = --signal ]; then
    edition=signal
    flags="$flags -DVELOCITY -DSONIFY"
fi
export TMPDIR="$PWD/local-data/videos/$edition/work"
export CLANG_MODULE_CACHE_PATH="$TMPDIR/modules"
clang++ -O3 -std=c++20 $flags -fobjc-arc -Wno-deprecated-declarations tools/resonance/render.mm -o "$TMPDIR/film" -framework Foundation -framework Metal -framework AVFoundation -framework CoreVideo -framework CoreMedia -framework CoreGraphics -framework CoreText -framework AppKit -framework ImageIO
clang++ -O3 -std=c++20 $flags -fobjc-arc -Wno-deprecated-declarations tools/resonance/finish.mm -o "$TMPDIR/finish" -framework Foundation -framework AVFoundation -framework CoreMedia -framework CoreVideo -framework CoreGraphics -framework ImageIO

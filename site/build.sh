#!/usr/bin/env bash
# Builds the site into a folder: the landing page with its demos, and the manual under manual/.
# Usage: site/build.sh [output folder] [--no-manual]
# Needs Emscripten on the path (source emsdk_env.sh), and Doxygen and CMake for the manual.
set -euo pipefail

root="$(cd "$(dirname "$0")/.." && pwd)"
out="$root/build/site"
manual=1
for argument in "$@"; do
	case "$argument" in
		--no-manual) manual=0 ;;
		*) out="$argument" ;;
	esac
done
mkdir -p "$out"
out="$(cd "$out" && pwd)"

# One thread: GitHub Pages cannot send the headers that browsers ask for before they allow shared memory
emcc -std=gnu17 -O3 -DNDEBUG -msimd128 -msse2 -ffp-contract=off -Wall -Wextra \
	-I"$root/include" -I"$root/benchmark/fluid" \
	"$root"/src/*.c "$root/benchmark/fluid/scene.c" "$root/site/demo.c" \
	-o "$out/demo.js" \
	-sMODULARIZE -sEXPORT_ES6 -sENVIRONMENT=web -sALLOW_MEMORY_GROWTH -sFILESYSTEM=0 \
	-sEXPORTED_RUNTIME_METHODS=HEAPF32,UTF8ToString

cp "$root"/site/{index.html,style.css,main.js,rubik.woff2,rubik-OFL.txt} "$root/docs/images/fluidfun.svg" "$out"

if [ "$manual" = 1 ]; then
	work="$(mktemp -d)"
	trap 'rm -rf "$work"' EXIT
	cmake -S "$root" -B "$work" -DBOX2D_DOCS=ON -DBOX2D_SAMPLES=OFF -DBOX2D_UNIT_TESTS=OFF > /dev/null
	cmake --build "$work" --target doc > "$work/doc.log" || { tail -30 "$work/doc.log"; exit 1; }
	rm -rf "$out/manual"
	cp -R "$work/docs/html" "$out/manual"
fi

echo "Built $out"

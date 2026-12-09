#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p out
find src/main/java -name '*.java' > out/sources.txt
javac -d out @out/sources.txt
echo "Built into out/ (run: java -cp out phylotree.Main --help)"

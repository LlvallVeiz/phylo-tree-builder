#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
./build.sh
javac -cp out -d out tests/TestMain.java
java -cp out TestMain

{ echo "Get[\"FIRE6.m\"]; result = FIRE\`CompareTables[\"$1\", \"$2\"]; Put[result, \"tests/outputs/diff.out\"];"; } | math > /dev/null
diff tests/outputs/diff.out tests/etalon/diff.out

set -eu
cd /tmp
curl --retry 3 -fsSL https://files.pythonhosted.org/packages/a3/23/0f7ac6e39e60c8a7ae385cc8da372d7d1608c087f8d5fa9d99e6bb130466/pynauty-2.8.8.1.tar.gz -o nauty.tar.gz
echo '454d3b0e605d649d13478afb090daef4a152f15c4a337a391fe69fded7e683f2  nauty.tar.gz' | sha256sum -c -
tar xf nauty.tar.gz
cd pynauty-2.8.8.1/src/nauty2_8_8
sh configure > /tmp/conf.log
make -j4 genbg geng >/tmp/gen.log 2>&1 || { tail /tmp/gen.log; exit 1; }
for n in 3 4 5 6 7 8 9 10 11 12 13 14; do
  ./genbg -c -Z1 -D3 -d3 "$n" "$n" "$XIPER_RUN_OUT/g$n.g6"
  if [ "$n" -le 11 ]; then ./genbg -c -D3 -d3 "$n" "$n" "$XIPER_RUN_OUT/a$n.g6"; fi
  if [ $((n%2)) = 0 ]; then ./geng -c -d3 -D3 "$n" "$XIPER_RUN_OUT/c$n.g6"; fi
done
wc -l "$XIPER_RUN_OUT"/*.g6
cd "$XIPER_RUN_OUT"
for f in *.g6;do gzip -cn "$f" | base64 -w 512 > "$f.b64";done

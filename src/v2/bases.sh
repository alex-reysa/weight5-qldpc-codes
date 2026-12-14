set -eu
cd /tmp
curl --retry 3 -fsSL https://pallini.di.uniroma1.it/nauty2_9_3.tar.gz -o nauty.tar.gz
echo '9fc4edae04f88a0f5883985be3b39cf7f898fd6cc96e96b9ee25452743cc1b5b  nauty.tar.gz' | sha256sum -c -
tar xf nauty.tar.gz
cd nauty2_9_3
./configure > /tmp/conf.log
make -j4 genbg geng >/tmp/gen.log 2>&1 || { tail /tmp/gen.log; exit 1; }
for n in 3 4 5 6 7 8 9 10 11 12 13 14; do
  ./genbg -c -Z1 -D3 -d3 "$n" "$n" "$XIPER_RUN_OUT/g$n.g6"
  if [ "$n" -le 11 ]; then ./genbg -c -D3 -d3 "$n" "$n" "$XIPER_RUN_OUT/a$n.g6"; fi
  if [ $((n%2)) = 0 ]; then ./geng -c -d3 -D3 "$n" "$XIPER_RUN_OUT/c$n.g6"; fi
done
wc -l "$XIPER_RUN_OUT"/*.g6

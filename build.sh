set -eu
for pair in solver:solver patch:patch elements:fem; do
 g++ -std=c++17 -O3 -shared -fPIC "${pair%:*}.cpp" -o "${pair#*:}.so"
done

g++ -std=c++17 -O3 -march=native -ffp-contract=off -fPIC -shared fast.cpp -o fast.so
g++ -std=c++17 -O3 -shared -fPIC mirror.cpp -o mirror.so

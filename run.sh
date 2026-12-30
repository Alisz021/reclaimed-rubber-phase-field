set -eu
if test -f extended_reference.csv; then echo 'Use a fresh extraction or resume with extend.py'; exit 1; fi
bash build.sh
python bench.py
python gridrun.py
python checkfast.py
python reconstruct.py
mv extended.csv extended_reference.csv
python extend.py
python factorial.py
python paired.py
python plane.py
python refine.py
python audit.py
python additional.py
python mechanics.py
python drop.py
python thresholds.py
python gripcheck.py
python verify.py
python newplots.py

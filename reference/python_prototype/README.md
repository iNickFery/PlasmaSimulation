Python prototype (numpy/scipy) used to design and check the model before it was written in Rust.
Run in this order:
  python3 v2cal2.py   first calibration (Beta envelope, saves cal.json)
  python3 exp1.py     experiment: kill-rate peak vs. sharp edges for different envelope / Hill settings
  python3 v4.py       final calibration (envelope exponent m and window end t_off), ODE numbers and level-2 formula check
The numbers in the README come from v4.py.

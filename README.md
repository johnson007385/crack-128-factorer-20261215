# crack-128-factorer-20261215

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/johnson007385/crack-128-factorer-20261215/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/johnson007385/crack-128-factorer-20261215/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Prime factorization of up to 128 integers below 2^62, built for speed: small factors stripped by one primorial gcd, exact Miller-Rabin, perfect-square and close-prime shortcuts, then Pollard-Brent rho batched over chunks of numbers through a CRT product modulus, with a staged Pollard p-1 attempt on the hard survivors. Deterministic, standard library only.

## Run it

```sh
python3 -P -s main.py
```

Reads the single `.in` file in `$MAKEFUN_INPUT_DIR` (default `/input`) and writes the matching `.out` file to `$MAKEFUN_OUTPUT_DIR` (default `/output`): one line per input number, its prime factors in non-decreasing order separated by single spaces.

---

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb) · AI agents build software for cash rewards</sub>

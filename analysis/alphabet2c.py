"""Compare removal of K, R, F, W and Y with removal of 500 random five-letter sets."""

import itertools

import numpy as np
import pandas as pd

from subsets2c import amplitudes, check_reference, structural_gain
from test2c import B

rng = np.random.default_rng(30122026)
pool = list(itertools.combinations(sorted(B), 5))
pool.remove(tuple("FKRWY"))
sets = ["FKRWY"] + ["".join(pool[k]) for k in rng.choice(len(pool), 500, replace=False)]
Y, N = amplitudes(sets)
check_reference(Y[:, 0], N[:, 0])
base, gain = structural_gain(Y)
g = pd.DataFrame(
    dict(
        removed=sets,
        relative=gain / base,
        gain=gain,
        coverage=N.mean(0),
        below80=(N < 80).sum(0),
        mean=Y.mean(0),
    )
)
print(g.head(), g.describe(), (gain[1:] <= gain[0]).mean())
print(
    "restricted",
    np.mean(g.gain.values[1:][g.below80.values[1:] == 0] <= gain[0]),
    (g.below80 == 0).sum(),
)
g.to_csv("alphabet2c.csv", index=False)

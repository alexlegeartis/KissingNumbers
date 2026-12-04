# 36D Coxeter–Todd block rotation and exact exchange

The checked configuration has **506,646** vectors of squared norm 12,
a gain of **18** over the [506,628-point incumbent](../dim36-ct-neutral-reheat/).
A neutral block rotation opened an exchange with an oppositely
oriented copy. The final modification removes 344 points and adds 362.

`stock.py` reconstructs the pinned incumbent in its integral
Coxeter–Todd Gram. `exchange.npz` contains the literal deleted and added
integer rows. `verify.py` checks the support of the deletion, the
population, and all added-to-retained and added-to-added products.
Its binary64 matrix products are exact integers by the checked absolute
bound. The unchanged products are inherited from the incumbent.
`verification.json` records the successful replay.

Run `OPENBLAS_NUM_THREADS=1 python3 -B verify.py` with NumPy.

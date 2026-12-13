import sys
from stages import run
print(run(3, [(0, 1, 2), (1, 2, 1)], 0, 2, 5, J=8, verbose=False), flush=True)
print(run(2, [(0, 1, 2), (1, 0, 1), (0, 1, 1)], 0, 1, 6, J=8, verbose=False), flush=True)

import importlib.util
import numpy as np

spec = importlib.util.spec_from_file_location("pg", "research-hilbert6/pseudo-f-gap.py")
pg = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pg)

D, N = pg.assemble(pg.maxw, 8, 0.5, 32, 8)
pairs = pg.basis_pairs(8)
idx = {p: i for i, p in enumerate(pairs)}
nv = np.zeros(45)
nv[idx[(0, 0)]] = 2.0
nv[idx[(2, 0)]] = 1.0
nv[idx[(0, 2)]] = 1.0

L = np.linalg.cholesky(N)
A = np.linalg.solve(L, D)
A = np.linalg.solve(L, A.T).T
w, V = np.linalg.eigh(A)
y = L.T @ nv
print("A@(L^T null[r2]) norm =", np.linalg.norm(A @ y), " |y| =", np.linalg.norm(y))
print("first 8 eig =", np.round(w[:8], 6))
for j in range(5):
    ov = abs(V[:, j] @ y) / (np.linalg.norm(V[:, j]) * np.linalg.norm(y))
    print(" eig", j, "overlap with L^T null[r2] =", ov)
# also check D on the exact null direction in mixed representation
print("D@null[r2] =", np.linalg.norm(D @ nv))
print("N diag ratio check: N[20,20]=", N[idx[(2, 0)], idx[(2, 0)]], " expect 2")

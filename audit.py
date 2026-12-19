"""Independent meridian ODE, constrained linear elements and polar areas. Floating point only."""

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import eigh, null_space


def shoot(u):
    H = (8 + u) / 6

    # Signed meridian arclength, integrated backwards from upper contact.
    def ode(t, y):
        r, v, p, z, vol, W = y
        k = 2 * H - p / r
        return v, -p * k, v * k, p, np.pi * r * r * p, 2 * np.pi * r * H * H

    def event(t, y):
        return y[1]

    event.terminal = True
    sol = solve_ivp(
        ode,
        (0, -2),
        [0.6, -0.6, 0.8, 0, 0, 0],
        events=event,
        dense_output=True,
        rtol=1e-13,
        atol=1e-15,
        method="DOP853",
    )
    assert sol.status == 1
    b, v, p, dz, vol, W = sol.y[:, -1]
    assert abs(p - 1) < 2e-12
    a = 0.8 - dz
    V = -2 * vol - 2 * np.pi * 0.2**2 * 2.8 / 3
    return H, sol, np.array([a, -sol.t[-1], V, -2 * W])


def modes(u, n):
    H, sol, row = shoot(u)
    a, s, V, W = row
    x = np.linspace(-s, s, n + 1)
    h = x[1] - x[0]
    M, K, D = [np.zeros((n + 1, n + 1)) for _ in range(3)]
    d = np.array([-1.0, 1.0]) / h
    g, weights = np.polynomial.legendre.leggauss(5)
    for t, w in zip(g, weights):
        N = np.array([(1 - t) / 2, (1 + t) / 2])
        r, _, p = sol.sol(abs(x[:-1] + h * N[1]) - s)[:3]
        pot = (p / r) ** 2 + (2 * H - p / r) ** 2
        for i in range(2):
            for j in range(2):
                a1 = np.arange(n) + i
                a2 = np.arange(n) + j
                f = w * h / 2 * r
                M[a1, a2] += f * N[i] * N[j]
                K[a1, a2] += f * (d[i] * d[j] - pot * N[i] * N[j])
                D[a1, a2] += f * N[i] * N[j] / r**2
    p = sol.sol(abs(x) - s)[2]
    neg = np.pi * p @ K @ p - 2 * np.pi * 0.6 * 0.8**2 + np.pi * p @ D @ p
    K[0, 0] += 0.6
    K[-1, -1] += 0.6
    Q = np.pi * p @ (K + D) @ p
    Z = null_space(M.sum(axis=0)[None, :])

    def low(A, B):
        return eigh(A, B, subset_by_index=[0, 0], eigvals_only=True)[0]

    eig = [low(Z.T @ K @ Z, Z.T @ M @ Z), low(K + D, M), low(K + 4 * D, M)]
    return np.array([*row, Q, *eig, neg])


def dual(n):
    # Sample a strictly convex ellipse by inverse gnomonic projection.
    t = 2 * np.pi * np.arange(n) / n
    x = np.stack([0.85 * np.cos(t) + 0.13, 0.52 * np.sin(t), np.ones(n)], axis=1)

    def norm(y):
        return y / np.linalg.norm(y, axis=1)[:, None]

    x = norm(x)
    y = np.roll(x, -1, axis=0)
    length = np.arccos(np.sum(x * y, axis=1)).sum()
    p = -norm(np.cross(x, y))
    q = np.roll(p, -1, axis=0)
    assert np.max(x @ p.T) < 1e-12
    z = np.array([0, 0, -1])
    area = (
        2
        * np.arctan2(
            abs(np.cross(p, q) @ z), 1 + p @ z + q @ z + np.sum(p * q, axis=1)
        ).sum()
    )
    assert abs(area + length - 2 * np.pi) < 1e-10
    print(
        "dual polygon",
        n,
        "perimeter, polar area, defect",
        length,
        area,
        area + length - 2 * np.pi,
    )


def main():
    import re
    from pathlib import Path

    lines = Path("check_output.txt").read_text().splitlines()
    for u in (-1, 0, 1):
        print(
            "u =",
            u,
            "elements | a, s, V, W, Q[p cos], lowest modes 0*, 1, 2, Q reversed",
        )
        ref = np.array(
            [float(v) for v in re.findall(r"\[([\d.+-]+) ", lines[4 + 2 * u])]
        )
        for n in (48, 96, 192):
            row = modes(u, n)
            print(n, *["%.9g" % v for v in row])
            assert np.max(abs(ref[:4] - row[:4])) < 3e-11
            assert row[5] > 0 and row[7] > 0 and row[8] < 0
        q = 0.0 if not u else ref[-1]
        assert abs(row[4] - q) < 1e-4
        assert abs(row[6]) < 1e-4 if not u else row[6] * u < 0
    for n in (12, 40, 128, 384):
        dual(n)


if __name__ == "__main__":
    main()

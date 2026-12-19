"""Draw the actual meridian sections, not a hypothetical surface with a handle."""

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from audit import shoot

plt.rcParams.update(
    {"font.family": "DejaVu Sans", "text.color": "#142f45", "font.size": 11}
)
fig, axs = plt.subplots(1, 3, figsize=(10, 5.1))
for u, ax, label, shade, Q in zip(
    (-1, 0, 1),
    axs,
    ("Strictly stable", "Two zero modes", "Unstable"),
    ("#096657", "#175995", "#a7432c"),
    ("+0.60319", "0", "−0.60319"),
):
    H, sol, (a, s, _, _) = shoot(u)
    t = np.linspace(-s, 0, 600)
    r, _, _, z = sol.sol(t)[:4]
    z = z - z[0]
    ax.fill_betweenx(
        np.r_[-z[::-1], z], -np.r_[r[::-1], r], np.r_[r[::-1], r], color="#a0deda"
    )
    for sign in (1, -1):
        ax.add_patch(
            Circle((0, sign * a), 1, edgecolor="#648192", facecolor="#e6edf1", lw=1.35)
        )
        for w in (1, -1):
            ax.plot(w * r, sign * z, lw=2, color=shade)
            ax.plot(w * 0.6, sign * z[-1], "o", color=shade, ms=4)
    ax.set(xlim=(-1.16, 1.16), ylim=(-1.55, 1.55), aspect="equal")
    ax.axvline(0, ymin=.16, ymax=.84, color="#597488", ls=(0, (4, 4)), lw=0.8)
    ax.axis("off")
    ax.set_title(label, fontsize=14, pad=10, weight="bold", color=shade)
    ax.text(0.5, 0.93, f"a = {a:.5f}", ha="center", va="center", transform=ax.transAxes)
    ax.text(
        0.5,
        0.06,
        "u = " + ("−1" if u < 0 else str(u)),
        ha="center",
        transform=ax.transAxes,
    )
    ax.text(
        0.5,
        -0.105,
        r"$Q[p\,\cos\phi]$ = " + Q,
        ha="center",
        weight="bold",
        transform=ax.transAxes,
        color=shade,
        fontsize=12,
    )
fig.subplots_adjust(left=0.025, right=0.975, bottom=0.19, top=0.855, wspace=0.12)
fig.text(
    0.5,
    0.032,
    "Unit solids   /   right angles   /   contact radius 0.6   /   fixed volume for each stability test",
    ha="center",
)
fig.savefig("controls.png", dpi=190, facecolor="white")

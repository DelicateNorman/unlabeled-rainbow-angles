import numpy as np
from matplotlib import pyplot as plt
from demo import kc, A, g, bows

navy = "#162f4c"
green = "#056457"
orange = "#b4510c"
plt.rcParams.update(
    {
        "font.size": 10,
        "text.color": navy,
        "xtick.color": navy,
        "ytick.color": navy,
        "axes.labelcolor": navy,
    }
)
fig, (a, b) = plt.subplots(1, 2, figsize=(9.6, 2.85))
s = np.linspace(0, A, 400)
for v, color, lab in [(kc, green, "profile A"), (-kc, orange, "profile B")]:
    y = g(s, v)
    a.plot(
        np.sqrt(s / A) * np.exp(y),
        1000 * np.sqrt(A) * np.expm1(-y),
        c=color,
        lw=2,
        label=lab,
    )
a.set(xlim=(0, 1), xlabel="radius", ylabel=r"$10^3(n-4/3)$")
a.set_title("Distinct radial profiles", weight="bold", fontsize=11)
a.legend(frameon=False, loc="upper right", fontsize=8)
X = 2 ** np.arange(5, 19)
z = [bows(X[-1], k)[0] for k in (kc, -kc)]
for unlabel, color in ((False, orange), (True, green)):

    def err(n):
        x, y = [np.sort(v[:n]) if unlabel else v[:n] for v in z]
        return 1000 * np.max(np.abs(x - y))

    b.loglog(
        X,
        list(map(err, X)),
        "o-",
        c=color,
        ms=3,
        label="sorted" if unlabel else "by order",
    )
b.set(xlabel="number of ray orders", ylabel="max angle gap (mrad)", ylim=(0.012, 1.6))
b.set_title("Same data, two ways to match", weight="bold", fontsize=11)
b.legend(frameon=False, loc="lower left")
for ax in (a, b):
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color("#bdced5")
    ax.tick_params(length=3, color="#bdced5", which="both")
fig.tight_layout()
fig.savefig("orders.png", dpi=230, bbox_inches="tight")

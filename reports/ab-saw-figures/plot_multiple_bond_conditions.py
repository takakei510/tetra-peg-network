"""AB-SAWの多重結合の許可・禁止を説明する模式図を作る。"""

import argparse
from pathlib import Path

from plot_report_figures import plt, setup_font


HERE = Path(__file__).resolve().parent

A_COLOR = "#285a83"
B_COLOR = "#ae5262"
BOND_COLOR = "#293f51"


def molecule(ax, x, label, color):
    """分子の中心と4本の腕、その末端を描く。"""
    for dx in (-0.52, 0.52):
        for y in (-0.35, 0.35):
            ax.plot([x, x + dx], [0, y], color=color, linewidth=1.8, zorder=1)
            ax.scatter(x + dx, y, s=19, color=color, zorder=3)
    ax.scatter(x, 0, s=515, color=color, zorder=4)
    ax.text(x, 0, label, color="white", ha="center", va="center",
            fontsize=12, weight="bold", zorder=5)


def draw_condition(ax, allow_multiple):
    """成立した結合を実線で示す。禁止条件の×は2本目の候補。"""
    for y in (0.35, -0.35):
        if allow_multiple or y > 0:
            ax.plot([-0.58, 0.58], [y, y], color=BOND_COLOR, linewidth=2.2, zorder=2)
        else:
            ax.plot([-0.52, 0.52], [y, y], color="#82919b", linewidth=1.4,
                    linestyle=(0, (3, 3)), zorder=2)
            ax.scatter(0, y, s=95, color=B_COLOR, marker="x", linewidths=2.2, zorder=4)
    molecule(ax, -1.1, "A", A_COLOR)
    molecule(ax, 1.1, "B", B_COLOR)
    ax.set_title("多重結合を許可" if allow_multiple else "多重結合を禁止",
                 fontsize=13, weight="bold", pad=9)
    label = "同じ分子対に2本成立（H₂の例）" if allow_multiple else "同じ分子対は最大1本"
    ax.text(0, -0.76, label, ha="center", va="center", color=BOND_COLOR, fontsize=10)
    ax.set(xlim=(-1.86, 1.86), ylim=(-0.96, 0.63))
    ax.set_aspect("equal")
    ax.axis("off")


def main():
    """図のPNG・SVGを指定フォルダに保存する。"""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--font", help="日本語フォントのパス")
    parser.add_argument("--output", type=Path, default=HERE / "figures" / "model")
    args = parser.parse_args()

    setup_font(args.font)
    fig, (allow_ax, ban_ax) = plt.subplots(1, 2, figsize=(8.2, 2.45), layout="constrained")
    draw_condition(allow_ax, allow_multiple=True)
    draw_condition(ban_ax, allow_multiple=False)
    args.output.mkdir(parents=True, exist_ok=True)
    for suffix in ("png", "svg"):
        path = args.output / f"00_multiple_bond_conditions.{suffix}"
        fig.savefig(path, dpi=300, facecolor="white")
        print(path.resolve())
    plt.close(fig)


if __name__ == "__main__":
    main()

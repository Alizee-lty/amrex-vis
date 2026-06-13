from __future__ import annotations

from pathlib import Path

import matplotlib
import matplotlib.pyplot as plt
import numpy as np

plt.rcParams.update({
    "font.family": "Times New Roman",
    "font.size": 10.5,
    "axes.labelsize": 10.5,
    "axes.titlesize": 14,
    "xtick.labelsize": 10.5,
    "ytick.labelsize": 10.5,
})


def _field_limits(field, symmetric=False, percentile=99.5):
    values = np.asarray(field, dtype=float)
    finite = values[np.isfinite(values)]
    if finite.size == 0:
        return -1.0, 1.0

    if symmetric:
        vmax = np.percentile(np.abs(finite), percentile)
        vmax = max(vmax, 1e-30)
        return -vmax, vmax

    vmin = np.percentile(finite, 100.0 - percentile)
    vmax = np.percentile(finite, percentile)
    if np.isclose(vmin, vmax):
        pad = max(abs(vmax), 1.0) * 1e-6
        return vmin - pad, vmax + pad
    return vmin, vmax


def plot_scalar_field_2d(
    x,
    y,
    field,
    title,
    output_path,
    cmap="viridis",
    symmetric=False,
    colorbar_label=None,
    xlim=None,
    ylim=None,
    aspect="auto",
    figsize=None,
):
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    vmin, vmax = _field_limits(field, symmetric=symmetric)

    if figsize is None:
        figsize = (7, 4.5)
    plt.figure(figsize=figsize)
    mesh = plt.pcolormesh(
        x,
        y,
        np.asarray(field).T,
        shading="auto",
        cmap=cmap,
        vmin=vmin,
        vmax=vmax,
    )
    plt.xlabel("x [m]")
    plt.ylabel("y [m]")
    plt.title(title)
    if xlim is not None:
        plt.xlim(xlim)
    if ylim is not None:
        plt.ylim(ylim)
    plt.gca().set_aspect(aspect)
    cbar = plt.colorbar(mesh)
    if colorbar_label:
        cbar.set_label(colorbar_label)
    plt.tight_layout()
    plt.savefig(output_path, dpi=200, bbox_inches="tight")
    plt.close()


def plot_four_panel_fields(
    x,
    y,
    fields,
    output_path,
    xlim=None,
    ylim=None,
    aspect="auto",
    figsize=None,
):
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    if figsize is None:
        figsize = (11, 7)
    fig, axes = plt.subplots(2, 2, figsize=figsize, constrained_layout=True)
    for ax, spec in zip(axes.flat, fields):
        vmin, vmax = _field_limits(spec["data"], symmetric=spec.get("symmetric", False))
        mesh = ax.pcolormesh(
            x,
            y,
            np.asarray(spec["data"]).T,
            shading="auto",
            cmap=spec.get("cmap", "viridis"),
            vmin=vmin,
            vmax=vmax,
        )
        ax.set_title(spec["title"])
        ax.set_xlabel("x [m]")
        ax.set_ylabel("y [m]")
        if xlim is not None:
            ax.set_xlim(xlim)
        if ylim is not None:
            ax.set_ylim(ylim)
        ax.set_aspect(aspect)
        if spec.get("invert_y", False):
            ax.invert_yaxis()
        cbar = fig.colorbar(mesh, ax=ax)
        if spec.get("colorbar_label"):
            cbar.set_label(spec["colorbar_label"])

    fig.savefig(output_path, dpi=200, bbox_inches="tight")
    plt.close(fig)


def plot_source_term_lines(
    x,
    series_specs,
    title,
    output_path,
):
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    plt.figure(figsize=(8, 3.8))
    for spec in series_specs:
        plt.plot(
            x,
            spec["y"],
            spec.get("style", "-"),
            linewidth=spec.get("linewidth", 1.5),
            label=spec["label"],
            color=spec.get("color"),
        )
    plt.xlabel("x")
    plt.ylabel("source term")
    plt.title(title)
    plt.grid(True)
    plt.legend()
    plt.tight_layout()
    plt.savefig(output_path, dpi=200, bbox_inches="tight")
    plt.close()

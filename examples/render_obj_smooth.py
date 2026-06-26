import math
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from mpl_toolkits.mplot3d.art3d import Poly3DCollection


def read_obj(path):
    vertices = []
    faces = []
    with open(path, "r", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("v "):
                _, x, y, z = line.split()
                vertices.append((float(x), float(y), float(z)))
            elif line.startswith("f "):
                parts = line.split()[1:]
                faces.append(tuple(int(p.split("/")[0]) - 1 for p in parts[:3]))
    return np.asarray(vertices, dtype=float), np.asarray(faces, dtype=int)


def face_colors(vertices, faces, base=(0.30, 0.62, 0.74), light=(0.35, -0.45, 0.82)):
    tris = vertices[faces]
    normals = np.cross(tris[:, 1] - tris[:, 0], tris[:, 2] - tris[:, 0])
    norms = np.linalg.norm(normals, axis=1)
    normals = normals / np.maximum(norms[:, None], 1e-12)
    light = np.asarray(light, dtype=float)
    light /= np.linalg.norm(light)
    diffuse = np.clip(normals @ light, 0.0, 1.0)
    shade = 0.32 + 0.68 * diffuse
    base = np.asarray(base, dtype=float)
    colors = np.clip(shade[:, None] * base[None, :], 0, 1)
    return np.c_[colors, np.ones(len(colors))]


def render_obj(input_obj, output_png):
    vertices, faces = read_obj(input_obj)
    vertices = vertices - vertices.mean(axis=0)
    scale = np.abs(vertices).max()
    vertices = vertices / scale
    tris = vertices[faces]

    fig = plt.figure(figsize=(8.8, 7.2), dpi=220)
    ax = fig.add_subplot(111, projection="3d")
    collection = Poly3DCollection(
        tris,
        facecolors=face_colors(vertices, faces),
        edgecolors="none",
        linewidths=0.0,
        antialiased=True,
    )
    collection.set_zsort("average")
    ax.add_collection3d(collection)
    ax.set_xlim(-1.05, 1.05)
    ax.set_ylim(-1.05, 1.05)
    ax.set_zlim(-1.05, 1.05)
    ax.set_box_aspect((1, 1, 1))
    ax.view_init(elev=23, azim=-43)
    ax.set_proj_type("ortho")
    ax.set_axis_off()
    ax.set_facecolor("white")
    fig.patch.set_facecolor("white")
    plt.subplots_adjust(left=0, right=1, bottom=0, top=1)
    Path(output_png).parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_png, dpi=220, facecolor="white", bbox_inches="tight", pad_inches=0)
    plt.close(fig)


def render_grid_surface(input_obj, output_png, ntheta, nphi):
    vertices, _ = read_obj(input_obj)
    expected = (ntheta + 1) * nphi
    if len(vertices) != expected:
        raise ValueError(f"expected {expected} vertices for grid, got {len(vertices)}")
    vertices = vertices - vertices.mean(axis=0)
    scale = np.abs(vertices).max()
    vertices = vertices / scale
    grid = vertices.reshape((ntheta + 1, nphi, 3))
    grid = np.concatenate([grid, grid[:, :1, :]], axis=1)
    x, y, z = grid[:, :, 0], grid[:, :, 1], grid[:, :, 2]

    radius = np.sqrt(x * x + y * y + z * z)
    radius = (radius - radius.min()) / max(radius.max() - radius.min(), 1e-12)
    facecolors = plt.cm.viridis(0.22 + 0.58 * radius)

    fig = plt.figure(figsize=(8.8, 7.2), dpi=240)
    ax = fig.add_subplot(111, projection="3d")
    ax.plot_surface(
        x,
        y,
        z,
        facecolors=facecolors,
        linewidth=0,
        edgecolor="none",
        antialiased=False,
        shade=True,
        rstride=1,
        cstride=1,
    )
    ax.set_xlim(-1.05, 1.05)
    ax.set_ylim(-1.05, 1.05)
    ax.set_zlim(-1.05, 1.05)
    ax.set_box_aspect((1, 1, 1))
    ax.view_init(elev=23, azim=-43)
    ax.set_proj_type("ortho")
    ax.set_axis_off()
    ax.set_facecolor("white")
    fig.patch.set_facecolor("white")
    plt.subplots_adjust(left=0, right=1, bottom=0, top=1)
    Path(output_png).parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_png, dpi=240, facecolor="white", bbox_inches="tight", pad_inches=0)
    plt.close(fig)


if __name__ == "__main__":
    if len(sys.argv) == 3:
        render_obj(sys.argv[1], sys.argv[2])
    elif len(sys.argv) == 5:
        render_grid_surface(sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]))
    else:
        raise SystemExit("usage: render_obj_smooth.py input.obj output.png [ntheta nphi]")

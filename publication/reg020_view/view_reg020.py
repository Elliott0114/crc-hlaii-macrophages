"""Display Hoechst fluorescence and independently reconstructed territories in the Fig. 4 field."""
import argparse
import hashlib
from pathlib import Path
import struct
import zlib
from urllib.request import Request, urlopen

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

DIRECTORY = Path(__file__).resolve().parent
ARCHIVE = ("https://storage.googleapis.com/spatial-mac-data/Analysis_code_and_tab_data/"
           "CODEX/stacked_TIF_images/CRC_stacked_TIFs_with_channel_names.zip")
GENERATION = "1687921168020930"
MEMBER = b"reg020_montage.tif"
PLANE_HASH = "0cac92b5960390f6e9c39d86394c0e6c6938e3a5dcce5bc2e828e7d444f6982c"
WIDTH, HEIGHT = 4620, 3468
STRIP_OFFSET, STRIP_BYTES = 349, WIDTH * HEIGHT * 2
WINDOWS = [("dense", "High-density window", 3086, 1355), ("median", "Median-density window", 199, 1933)]


def public_strip():
    # The CRC archive contains a nested ZIP. Restart the outer Deflate stream at
    # its recorded stored block and check the member name before decoding the TIFF.
    start, size, step = 23864173509, 29884416, 4 * 1024**2
    data = bytearray()
    for left in range(start, start + size, step):
        right = min(left + step, start + size) - 1
        url = f"{ARCHIVE}?generation={GENERATION}&rangeStart={left}"
        request = Request(url, headers={"Range": f"bytes={left}-{right}"})
        with urlopen(request, timeout=60) as response:
            expected = f"bytes {left}-{right}/41230088629"
            if response.status != 206 or response.headers.get("Content-Range") != expected:
                raise ValueError("The repository did not return the verified archive range. Use --tiff instead.")
            chunk = response.read(right - left + 2)
        if len(chunk) != right - left + 1:
            raise ValueError("Incomplete source range.")
        data.extend(chunk)
    inner = zlib.decompressobj(-15, zdict=bytes(32768)).decompress(b"\0" + data[15620:])
    header = 190704
    if inner[header:header + 4] != b"PK\x03\x04":
        raise ValueError("Nested archive header differs from the verified source.")
    name_len, extra_len = struct.unpack_from("<HH", inner, header + 26)
    if inner[header + 30:header + 30 + name_len] != MEMBER:
        raise ValueError("Source member mismatch.")
    payload = header + 30 + name_len + extra_len
    prefix = zlib.decompressobj(-15).decompress(inner[payload:], STRIP_OFFSET + STRIP_BYTES)
    return prefix[STRIP_OFFSET:]


def read_plane(tiff=None):
    if tiff:
        with tiff.open("rb") as source:
            source.seek(STRIP_OFFSET)
            strip = source.read(STRIP_BYTES)
    else:
        strip = public_strip()
    if hashlib.sha256(strip).hexdigest() != PLANE_HASH:
        raise ValueError("Hoechst1 plane differs from the verified reg020 source.")
    return np.frombuffer(strip, dtype=">u2").reshape(HEIGHT, WIDTH)


def draw(plane, output):
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "pdf.fonttype": 42})
    fig, axes = plt.subplots(2, 2, figsize=(6.8, 8.45))
    fig.subplots_adjust(left=.073, right=.96, bottom=.177, top=.86, wspace=.05, hspace=.1)
    fig.text(.075, .963, "Nuclear fluorescence and reconstructed cell territories", fontsize=13, weight="bold")
    fig.text(.075, .933, "Colorectal CODEX field reg020  ·  Fig. 4a–b", fontsize=10)
    upper = np.sqrt(np.percentile(plane[::4, ::4], 99.5))
    with np.load(DIRECTORY / "reg020_windows.npz", allow_pickle=False) as data:
        for (key, label, x, y), row in zip(WINDOWS, axes):
            roi = plane[y:y+180, x:x+180]
            territory = data[key + "_territories"]
            centres = data[key + "_centres"]
            boundary = np.zeros(territory.shape, dtype=bool)
            core = territory[1:-1, 1:-1]
            boundary[1:-1, 1:-1] = ((core > 0) & ((core != territory[:-2, 1:-1]) |
                (core != territory[2:, 1:-1]) | (core != territory[1:-1, :-2]) |
                (core != territory[1:-1, 2:])))
            for column, ax in enumerate(row):
                ax.imshow(np.sqrt(roi.astype(float)), cmap="gray", vmin=0, vmax=upper, interpolation="nearest")
                if column == 1:
                    overlay = np.zeros((*roi.shape, 4))
                    overlay[:, :, :3] = [.17, .84, .90]
                    overlay[:, :, 3] = boundary * .9
                    ax.imshow(overlay, interpolation="nearest")
                    ax.scatter(*centres.T, s=8, facecolors="none", edgecolors="#ffce62", linewidths=.7)
                ax.plot([8, 8+10/.37744], [170, 170], color="white", lw=2)
                ax.text(8, 164, "10 µm", color="white", fontsize=8)
                ax.set(xticks=[], yticks=[], xlim=(-.5, 179.5), ylim=(179.5, -.5))
            row[0].set_ylabel(label, fontsize=9)
    axes[0, 0].set_title("Source Hoechst1 fluorescence", fontsize=10)
    axes[0, 1].set_title("Same window with segmentation", fontsize=10)
    fig.legend(handles=[Line2D([], [], color="#167a87", label="Reconstructed territory"),
                        Line2D([], [], linestyle="none", marker="o", markeredgecolor="#9a6800",
                               markerfacecolor="none", label="Deposited cell centre")],
               loc="lower center", bbox_to_anchor=(.5,.11), ncol=2, frameon=False)
    fig.text(.075,.088,"Each row shows the same 180 × 180 native pixels with a common display scale.", fontsize=8.2)
    fig.text(.075,.069,"Territories extend three pixels beyond independently segmented nuclei. Original cell outlines were unavailable.", fontsize=7.6)
    fig.text(.075,.043,"Image source: Matusiak et al., Cancer Discovery (2024), doi:10.1158/2159-8290.CD-23-1300.", fontsize=7.9)
    fig.text(.075,.025,"Crops, fluorescence display and segmentation overlay prepared for the present analysis.", fontsize=7.9)
    fig.savefig(output, dpi=300)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--from-source", action="store_true", help="Read about 30 MB from the original archive.")
    mode.add_argument("--tiff", type=Path, help="Read the first plane of a local reg020_montage.tif.")
    parser.add_argument("--out", type=Path, default=Path("reg020_fluorescence_QC.pdf"))
    args = parser.parse_args()
    draw(read_plane(args.tiff), args.out)

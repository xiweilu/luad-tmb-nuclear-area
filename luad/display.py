"""Create Figure 2 display inputs locally from the original JPEG tiles."""

import json
import shutil
from pathlib import Path

import cv2
import numpy as np
import pandas as pd
import torch
from PIL import Image
from skimage.measure import find_contours

from .imaging import segment
from .sampling import draws, read


def prepare(workspace, model, fetch):
    """fetch(cohort, case_id, key) returns (path_to_jpeg, mpp_x, mpp_y)."""
    root = Path(workspace)
    out = root / "Figure2" / "Masks"
    images = out.parent / "images"
    out.mkdir(parents=True, exist_ok=True)
    images.mkdir(exist_ok=True)
    tiles = []
    cells = []
    lines = []
    for name in ["TCGA", "Hospital"]:
        folder = root / name
        values = read(folder / "paired.csv", index_col="case_id").p90.dropna()
        k = (values - values.median()).abs().idxmin()
        rows = draws(folder)
        group = rows[(rows.case_id == k) & (rows.arm != "pool")]
        assert len(group) == 16
        for r in group.itertuples():
            arm, draw, key = r.arm, r.draw, r.patch_key
            nm = f"{name}_{arm}_{draw}"
            path, mx, my = fetch(name, k, key)
            unit = mx * my / 4
            assert unit > 0
            with Image.open(path) as image:
                assert image.format == "JPEG" and image.size == (256, 256)
                rgb = np.asarray(image.convert("RGB"))
            shutil.copyfile(path, images / (nm + ".jpg"))
            x = cv2.resize(rgb, (512, 512), interpolation=cv2.INTER_CUBIC)
            with torch.inference_mode():
                p = model(
                    torch.tensor(x.transpose(2, 0, 1)[None], dtype=torch.float32) / 255
                )[0]
                assert torch.isfinite(p).all()
            raw, prob = segment(p)
            size = np.bincount(raw.ravel())
            keep = size >= 40
            keep[np.unique(np.r_[0, raw[0], raw[-1], raw[:, 0], raw[:, -1]])] = False
            cls = (
                np.stack([np.bincount(raw.ravel(), q.ravel()) for q in prob]).argmax(0)
                + 1
            )
            cls[~keep] = 0
            ids = np.flatnonzero(keep)
            mask = np.where(keep[raw], raw, 0).astype("uint16")
            ref = json.loads((folder / "tiles" / k / f"{key}.json").read_text())
            a = size[cls == 1] * unit
            good = np.bincount(cls[ids], minlength=6)[1:].tolist() == ref[
                "counts"
            ] and np.allclose(a, ref["areas"], rtol=0, atol=1e-8)
            tiles.append(
                [
                    nm,
                    name,
                    arm,
                    draw,
                    mx,
                    my,
                    len(ids),
                    len(a),
                    np.percentile(a, 90) if len(a) else np.nan,
                    good,
                ]
            )
            for j in ids:
                y, x = np.where(mask == j)
                cells.append(
                    [nm, j, cls[j], size[j] * unit, x.mean() + 0.5, y.mean() + 0.5]
                )
                x0 = x.min() - 1
                y0 = y.min() - 1
                for bnd in find_contours(
                    (mask[y0 : y.max() + 2, x0 : x.max() + 2] == j).astype(float),
                    0.5,
                    fully_connected="high",
                ):
                    lines.append(
                        [
                            nm,
                            int(j),
                            int(cls[j]),
                            (bnd[:, 1] + x0 + 0.5).tolist(),
                            (bnd[:, 0] + y0 + 0.5).tolist(),
                        ]
                    )
    pd.DataFrame(
        tiles,
        columns="tile cohort arm draw mpp_x mpp_y kept neoplastic P90 match".split(),
    ).to_csv(out / "tiles.csv", index=False)
    pd.DataFrame(cells, columns="tile id type area x y".split()).to_csv(
        out / "nuclei.csv", index=False
    )
    (out / "contours.json").write_text(json.dumps(lines, separators=(",", ":")))
    assert all(x[-1] for x in tiles)

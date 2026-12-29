"""CPU extraction, with separate environments for GrandQC and UNI."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import re
import tempfile

import cv2
import numpy as np
from PIL import Image
import torch

from .imaging import accepted, spatial_cap, encode, load_uni

QC_HASH = "cda7506dbb2e21be1410077d4f55632e7073fe068cf318df8fbc185a66806ecf"
UNI_HASH = "56ef09b44a25dc5c7eedc55551b3d47bcd17659a7a33837cf9abc9ec4e2ffb40"


def load_qc(path):
    import segmentation_models_pytorch as smp

    raw = Path(path).read_bytes()
    if hashlib.sha256(raw).hexdigest() != QC_HASH:
        raise ValueError("Expected the original GrandQC MPP1 checkpoint")
    # Legacy full model. Only deserialize the exact verified bytes.
    import io
    legacy = torch.load(io.BytesIO(raw), map_location="cpu", weights_only=False)
    net = smp.Unet(encoder_name="timm-efficientnet-b0", encoder_weights=None,
                   classes=8, activation=None)
    net.load_state_dict(legacy.state_dict(), strict=True)
    net.segmentation_head[-1] = torch.nn.Softmax(dim=1)
    return net.eval()


def predict(net, rgb):
    x = rgb.astype(np.float32) / 255
    x -= np.array([.485, .456, .406], np.float32)
    x /= np.array([.229, .224, .225], np.float32)
    with torch.inference_mode():
        p = net(torch.from_numpy(x.transpose(2, 0, 1).copy())[None]).numpy()[0]
    if p.shape != (8, 512, 512) or not np.allclose(p.sum(0), 1, atol=1e-5):
        raise ValueError("Invalid GrandQC probabilities")
    return p.argmax(0).astype(np.uint8)


def read_rgb(slide, xy, level, size, side):
    rgba = slide.read_region(xy, level, size)
    base = Image.new("RGB", rgba.size, "white")
    base.paste(rgba, mask=rgba.getchannel("A"))
    return np.asarray(base.resize((side, side), Image.Resampling.LANCZOS))


def geometry(slide):
    mx, my = (float(slide.properties["openslide.mpp-" + a]) for a in "xy")
    if not all(math.isfinite(v) and v > 0 for v in (mx, my)):
        raise ValueError("Invalid microns per pixel")
    level = slide.get_best_level_for_downsample(min(.5 / mx, .5 / my))
    ds = slide.level_downsamples[level]
    sx, sy = round(128 / mx), round(128 / my)
    rw, rh = round(128 / mx / ds), round(128 / my / ds)
    fw, fh = rw * ds, rh * ds
    qlevel = slide.get_best_level_for_downsample(min(1 / mx, 1 / my))
    qs = slide.level_downsamples[qlevel]
    qw, qh = round(4 * sx / qs), round(4 * sy / qs)
    qx, qy = qw * qs * mx / 512, qh * qs * my / 512
    ax, ay = fw * mx / 256, fh * my / 256
    if max(abs(ax-.5), abs(ay-.5), abs(qx-1), abs(qy-1)) >= .01:
        raise ValueError("Physical sampling outside calibration tolerance")
    return dict(mx=mx, my=my, sx=sx, sy=sy, level=level, size=(rw, rh),
                fw=fw, fh=fh, qlevel=qlevel, qsize=(qw, qh), qx=qx, qy=qy,
                mpp_x=ax, mpp_y=ay)


def candidates(slide, g):
    w, h = slide.dimensions
    thumb = np.asarray(slide.get_thumbnail((2048, 2048)))
    hsv = cv2.cvtColor(thumb, cv2.COLOR_RGB2HSV)
    mask = ((hsv[:, :, 1] > 8) & (hsv[:, :, 2] < 250)).astype(np.uint8)
    kernel = cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (5, 5))
    mask = cv2.morphologyEx(mask, cv2.MORPH_CLOSE, kernel)
    groups = set()
    for j, y in enumerate(range(0, h-math.ceil(g["fh"])+1, g["sy"])):
        for i, x in enumerate(range(0, w-math.ceil(g["fw"])+1, g["sx"])):
            u = int((x+g["fw"]/2) / w * mask.shape[1])
            v = int((y+g["fh"]/2) / h * mask.shape[0])
            if mask[v, u]:
                groups.add((j//4, i//4))
    return [(i*4*g["sx"], j*4*g["sy"]) for j, i in spatial_cap(sorted(groups), 128)]


def passing(g, dimensions, origin, classes):
    x0, y0 = origin
    w, h = dimensions
    for j in range(4):
        for i in range(4):
            x, y = x0+i*g["sx"], y0+j*g["sy"]
            if x+g["fw"] > w or y+g["fh"] > h:
                continue
            a = round((x-x0)*g["mx"]/g["qx"])
            b = round((y-y0)*g["my"]/g["qy"])
            c = round((x+g["fw"]-x0)*g["mx"]/g["qx"])
            d = round((y+g["fh"]-y0)*g["my"]/g["qy"])
            crop = classes[b:d, a:c]
            if min(crop.shape) < 120:
                raise ValueError("Misaligned QC crop")
            if accepted(crop):
                yield y, x


def cut(slide, net, out):
    g = geometry(slide)
    regions = candidates(slide, g)
    passed = []
    for xy in regions:
        rgb = read_rgb(slide, xy, g["qlevel"], g["qsize"], 512)
        passed.extend(passing(g, slide.dimensions, xy, predict(net, rgb)))
    coords = spatial_cap(sorted(passed), 1024)
    if not coords:
        raise ValueError("No passing tiles. Review slide and calibration.")
    for key, (y, x) in enumerate(coords):
        rgb = read_rgb(slide, (x, y), g["level"], g["size"], 256)
        ok, buf = cv2.imencode(".jpg", cv2.cvtColor(rgb, cv2.COLOR_RGB2BGR),
                               [cv2.IMWRITE_JPEG_QUALITY, 90])
        if not ok:
            raise ValueError("JPEG encoding failed")
        (out / f"{key:08d}.jpg").write_bytes(buf.tobytes())
    g.update(regions=len(regions), eligible=len(passed), yx=coords)
    (out / "tiles.json").write_text(json.dumps(g), encoding="utf8")


def features(folder, net, batch, factor):
    n = len(json.loads((folder / "tiles.json").read_text())["yx"])
    if not 1 <= n <= 1024 or batch < 1:
        raise ValueError("Invalid tile or batch count")
    values = np.empty((n, 1024), np.float32)
    for i in range(0, n, batch):
        images = []
        for k in range(i, min(i+batch, n)):
            buf = np.frombuffer((folder / f"{k:08d}.jpg").read_bytes(), np.uint8)
            img = cv2.imdecode(buf, cv2.IMREAD_COLOR)
            images.append(cv2.cvtColor(img, cv2.COLOR_BGR2RGB))
        block = encode(net, images, factor)
        if block.shape != (len(images), 1024) or not np.isfinite(block).all():
            raise ValueError("Invalid UNI output")
        values[i:i+len(images)] = block
    return values


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["cut", "features", "minus20", "plus20"])
    parser.add_argument("root", type=Path, help="cohort directory")
    parser.add_argument("case")
    parser.add_argument("weights", type=Path)
    parser.add_argument("--slide", type=Path)
    parser.add_argument("--batch", type=int, default=8)
    args = parser.parse_args()
    if not re.fullmatch(r"[A-Za-z0-9_-]+", args.case):
        parser.error("Expected a pseudonymous case ID")
    torch.set_num_threads(4)
    tiles = args.root / "tiles" / args.case
    if args.stage == "cut":
        import openslide
        if not args.slide or tiles.exists():
            parser.error("Supply --slide and a fresh output location")
        tiles.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=tiles.parent) as tmp:
            out = Path(tmp) / "result"
            out.mkdir()
            with openslide.OpenSlide(str(args.slide)) as slide:
                cut(slide, load_qc(args.weights), out)
            out.rename(tiles)
    else:
        target = args.root / args.stage / (args.case + ".npy")
        if target.exists():
            parser.error("Output already exists")
        with args.weights.open("rb") as f:
            if hashlib.file_digest(f, "sha256").hexdigest() != UNI_HASH:
                parser.error("Expected the study UNI checkpoint")
        factor = {"minus20": .8, "plus20": 1.2}.get(args.stage)
        values = features(tiles, load_uni(args.weights), args.batch, factor)
        target.parent.mkdir(parents=True, exist_ok=True)
        with target.open("xb") as f:
            np.save(f, values, allow_pickle=False)


if __name__ == "__main__":
    main()

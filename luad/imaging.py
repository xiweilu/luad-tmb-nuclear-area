"""Optional tile adapters. Supply local third-party packages and checkpoints."""

from pathlib import Path

import cv2
import numpy as np
import tomllib
import torch
from scipy.ndimage import label


# First available threshold set in the analysis configuration.
fg = np.array([0.6, 0.6, 0.5, 0.5, 0.5])
seed = np.array([0.6, 0.6, 0.6, 0.5, 0.5])


def accepted(crop):
    """Apply study cutoffs to an aligned GrandQC class map."""
    assert crop.size > 0 and crop.min() >= 0 and crop.max() <= 7
    fractions = np.bincount(crop.ravel(), minlength=8) / crop.size
    normal = fractions[1]
    artifact = fractions[2:7].sum()
    tissue = normal + artifact
    return tissue >= 0.5 and artifact / tissue <= 0.1 and fractions[0] <= 0.01


def spatial_cap(ordered, limit):
    """Pass spatially sorted regions (128) or accepted tile keys (1024)."""
    if len(ordered) <= limit:
        return ordered
    return [ordered[i] for i in np.linspace(0, len(ordered) - 1, limit, dtype=int)]


def load_uni(weights):
    import timm

    model = timm.create_model(
        "vit_large_patch16_224",
        pretrained=False,
        num_classes=0,
        init_values=1e-5,
        dynamic_img_size=True,
    )
    state = torch.load(weights, map_location="cpu", weights_only=True)
    model.load_state_dict(
        state.get("model", state.get("state_dict", state)), strict=True
    )
    return model.eval()


def encode(model, images, factor=None):
    """RGB uint8 images, already quality filtered, in tile order."""
    batch = []
    for rgb in images:
        assert rgb.shape == (256, 256, 3) and rgb.dtype == np.uint8
        if factor is not None:
            assert factor in (0.8, 1.2)
            hsv = cv2.cvtColor(rgb, cv2.COLOR_RGB2HSV)
            hsv[..., 1] = (
                np.rint(hsv[..., 1].astype(np.float32) * factor)
                .clip(0, 255)
                .astype(np.uint8)
            )
            rgb = cv2.cvtColor(hsv, cv2.COLOR_HSV2RGB)
        batch.append(cv2.resize(rgb, (224, 224), interpolation=cv2.INTER_LINEAR))
    x = np.asarray(batch, dtype=np.float32) / 255
    x = (x - np.array([0.485, 0.456, 0.406], np.float32)) / np.array(
        [0.229, 0.224, 0.225], np.float32
    )
    with torch.inference_mode():
        return model(torch.from_numpy(x.transpose(0, 3, 1, 2))).float().cpu().numpy()


def load_hover(weights):
    from src.multi_head_unet import get_model, load_checkpoint

    weights = Path(weights)
    config = tomllib.loads((weights / "params.toml").read_text())
    model = get_model(
        enc=config["encoder"],
        out_channels_cls=config["out_channels_cls"],
        out_channels_inst=config["inst_channels"],
        pretrained=False,
    )
    return load_checkpoint(model, weights / "train/best_model", "cpu").eval()


def segment(prediction):
    from skimage.segmentation import watershed
    instance = prediction[2:5].softmax(0).numpy()
    # Upstream proc_tile drops the first (background) channel before argmax.
    classes = prediction[6:].argmax(0).numpy()
    bg, core = instance[:2]
    included = classes < len(fg)
    idx = classes.clip(max=len(fg) - 1)
    mask = included & ((1 - bg) > fg[idx])
    markers, _ = label(included & (core > seed[idx]) & mask, structure=np.ones((3, 3)))
    nuclei = watershed(1 - core, markers, mask=mask, connectivity=2)
    return nuclei, np.arange(5)[:, None, None] == classes


def quantify(pred, pixel_area):
    nuclei, probs = segment(pred)
    sizes = np.bincount(nuclei.ravel())
    edge = np.unique(np.r_[0, nuclei[0], nuclei[-1], nuclei[:, 0], nuclei[:, -1]])
    keep = sizes >= 40
    keep[edge] = False
    scores = np.stack([np.bincount(nuclei.ravel(), p.ravel()) for p in probs])
    return scores[:, keep].argmax(0), sizes[keep] * pixel_area


def hover_record(model, rgb, case_id, key, mpp_x, mpp_y):
    """Map a 256-pixel tile to the per-tile JSON schema."""
    assert (
        rgb.shape == (256, 256, 3) and rgb.dtype == np.uint8 and min(mpp_x, mpp_y) > 0
    )
    h = cv2.cvtColor(rgb, cv2.COLOR_RGB2HSV)
    mask = (h[..., 1] > 8) & (h[..., 2] < 250)
    unit = mpp_x * mpp_y
    image = cv2.resize(rgb, (512, 512), interpolation=cv2.INTER_CUBIC)
    with torch.inference_mode():
        pred = model(
            torch.tensor(image.transpose(2, 0, 1)[None], dtype=torch.float32) / 255
        )[0]
        assert pred.shape == (11, 512, 512) and torch.isfinite(pred).all()
        ids, areas = quantify(pred, unit / 4)
    return dict(
        case_id=case_id,
        key=int(key),
        pixels=int(mask.sum()),
        tissue=float(mask.sum() * unit / 1e6),
        sat_sum=int(h[..., 1][mask].sum()),
        val_sum=int(h[..., 2][mask].sum()),
        counts=np.bincount(ids, minlength=5).tolist(),
        areas=areas[ids == 0].tolist(),
    )


def load_cellvit(checkpoint):
    from cellvit.models.cell_segmentation.cellvit_sam import CellViTSAM

    state = torch.load(checkpoint, map_location="cpu", weights_only=True)
    cfg = state["config"]
    assert (
        state["arch"] == "CellViTSAM"
        and cfg["model.backbone"].upper() == "SAM-H"
        and cfg["data.num_nuclei_classes"] == 6
    )
    model = CellViTSAM(
        None,
        cfg["data.num_nuclei_classes"],
        cfg["data.num_tissue_classes"],
        cfg["model.backbone"],
        regression_loss=cfg.get("model.regression_loss", False),
    )
    model.load_state_dict(state["model_state_dict"], strict=True)
    return model.eval(), cfg


def cellvit_record(model, cfg, rgb, case_id, key, mpp_x, mpp_y):
    assert min(mpp_x, mpp_y) > 0 and rgb.dtype == np.uint8
    mean = np.array(
        cfg.get("transformations.normalize.mean", [0.5] * 3), dtype=np.float32
    )
    std = np.array(
        cfg.get("transformations.normalize.std", [0.5] * 3), dtype=np.float32
    )
    assert rgb.shape == (256, 256, 3)
    pixels = (
        cv2.resize(rgb, (512, 512), interpolation=cv2.INTER_CUBIC).astype(np.float32)
        / 255
    )
    x = torch.from_numpy(((pixels - mean) / std).transpose(2, 0, 1).copy()).unsqueeze(0)
    with torch.no_grad():
        pred = {
            k: v.cpu()
            for k, v in model(x).items()
            if k in ("nuclei_type_map", "nuclei_binary_map", "hv_map")
        }
        assert all(torch.isfinite(v).all() for v in pred.values())
        masks, types = model.calculate_instance_map(pred, magnification=40)
    mask = masks[0].numpy().astype(int)
    sizes = np.bincount(mask.ravel())
    sizes[np.unique(np.r_[0, mask[0], mask[-1], mask[:, 0], mask[:, -1]])] = 0
    ids = np.flatnonzero(sizes >= 40)
    cls = np.array([int(types[0][i]["type"]) for i in ids], int)
    assert (cls >= 0).all() and (cls <= 5).all() and mask.max() < 65535

    return dict(
        case_id=case_id,
        key=int(key),
        areas=(sizes[ids][cls == 1] * (mpp_x * mpp_y / 4)).tolist(),
    )

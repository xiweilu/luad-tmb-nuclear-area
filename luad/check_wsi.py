"""CPU smoke test with synthetic slide data and deterministic model doubles."""
import json
from pathlib import Path
import tempfile

import numpy as np
from PIL import Image
import torch
from openslide import ImageSlide

from .wsi import cut, features, spatial_cap


class Slide(ImageSlide):
    @property
    def properties(self):
        return {"openslide.mpp-x": "0.5", "openslide.mpp-y": "0.5"}


def qc(batch):
    assert batch.shape == (1, 3, 512, 512)
    result = torch.zeros((1, 8, 512, 512))
    result[:, 1] = 1
    result[:, 1, :128, :128] = 0
    result[:, 2, :128, :128] = 1
    return result


def uni(batch):
    assert batch.shape[1:] == (3, 224, 224)
    return batch[:, 0].mean((1, 2))[:, None].expand(-1, 1024)


def main():
    torch.set_num_threads(2)
    image = np.full((1024, 1024, 3), [185, 100, 135], dtype=np.uint8)
    image[:256, 256:512, 0] = 225
    with tempfile.TemporaryDirectory() as tmp, Slide(Image.fromarray(image)) as slide:
        out = Path(tmp)
        cut(slide, qc, out)
        info = json.loads((out / "tiles.json").read_text())
        assert info["yx"] == [[y, x] for y in range(0, 1024, 256)
                              for x in range(0, 1024, 256) if x or y]
        values = features(out, uni, 4, None)
        assert values.shape == (15, 1024) and values[0, 0] > values[1, 0]
        assert np.allclose(values, features(out, uni, 1, None), atol=1e-6)
        assert len(spatial_cap(list(range(2048)), 1024)) == 1024
    print("Synthetic slide, QC exclusion, tile order and batch checks passed.")


if __name__ == "__main__":
    main()

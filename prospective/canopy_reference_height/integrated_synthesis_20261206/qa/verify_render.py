"""Read-only figure rendering audit: no refit, no raw-data download."""
from pathlib import Path
import base64, io, json, hashlib
import xml.etree.ElementTree as ET
import cairosvg
from PIL import Image

root = Path("prospective/canopy_reference_height/integrated_synthesis_20261206") / "figures"
out = Path("/tmp/batter-manuscript-qa")
out.mkdir(exist_ok=True)
names = ["Fig1_concept_and_support.svg", "Fig2_observed_partition.svg",
         "Fig3_capture_transfer.svg", "Fig4_joint_FD.svg", "Fig5_height_support.svg"]
receipt = []
for name in names:
    raw = (root / name).read_bytes()
    svg = ET.fromstring(raw)
    assert svg.tag == "{http://www.w3.org/2000/svg}svg"
    assert not any(t in raw for t in (b"NaN", b"Infinity", b"undefined"))
    for element in svg.iter():
        assert element.tag.split("}")[-1] not in {"script", "image", "foreignObject"}
    png = cairosvg.svg2png(bytestring=raw)
    (out / (name + ".png")).write_bytes(png)
    im = Image.open(io.BytesIO(png)).convert("RGB")
    assert im.width > 0 and im.height > 0
    im.thumbnail((1240, 950))
    buf = io.BytesIO()
    im.save(buf, format="JPEG", quality=76, optimize=True)
    enc = base64.b64encode(buf.getvalue()).decode("ascii")
    for i in range(0, len(enc), 1600):
        print(f"FIGURE_PREVIEW {name} {i//1600:04d} {enc[i:i+1600]}")
    receipt.append({"name": name, "svg_sha256": hashlib.sha256(raw).hexdigest(),
                    "png_sha256": hashlib.sha256(png).hexdigest(),
                    "size": [Image.open(io.BytesIO(png)).width, Image.open(io.BytesIO(png)).height]})
(out / "render_receipt.json").write_text(json.dumps(receipt, indent=2))
print("RENDER_RECEIPT " + json.dumps(receipt))
print("RENDER_PASS")

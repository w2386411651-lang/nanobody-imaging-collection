"""Read only the drawn paths in Heukers et al. Fig. 3D. No fitting or parameter inference."""
from pathlib import Path
import hashlib
import json
import sys

HERE = Path(__file__).resolve().parent
DEPS = HERE.parents[1] / ".research-deps"
if DEPS.is_dir():
    sys.path.insert(0, str(DEPS))
import pdfplumber

PDF = HERE / "source" / "met.pdf"
DIGEST = "2c102ff57802ad0216bed611a04270b8e808d8e17549455cbd18a3987324a247"


def extract():
    if hashlib.sha256(PDF.read_bytes()).hexdigest() != DIGEST:
        raise ValueError("Unexpected PDF version")
    with pdfplumber.open(PDF) as doc:
        # Page 7 has three placements. Rendered axes match the middle placement.
        paths = doc.pages[6].curves
        ticks = [round(paths[i]["x0"], 6) for i in range(348, 343, -1)]
        top = round(paths[349]["top"], 6)
        assert ticks == [407.14514, 420.7295, 434.312, 447.86264, 461.447]
        assert round(paths[355]["x0"], 6) == ticks[0]
        assert top == 441.81039 and round(paths[354]["top"], 6) == top
        decade = round((ticks[-1] - ticks[0]) / 4, 7)
        result = {}
        for name, i, expected, first, color in [
            ("met_human", 357, 700, 382, (0.784, 0.871, 0.976)),
            ("met_LS1", 356, 648, 358, (1.0, 0.502, 0.0)),
        ]:
            # Marker fills verify panel identification. They do not enter the series.
            assert all(paths[k]["fill"] and tuple(paths[k]["non_stroking_color"]) == color
                       for k in range(first, first + 24, 2))
            c = paths[i]
            assert c["stroke"] and not c["fill"] and round(c["linewidth"], 6) == 0.40797
            assert [p[0] for p in c["path"]] == ["m"] + ["l"] * (expected + 1)
            points = c["pts"]
            assert points[0] == points[1] == points[2]
            x = [round(a - ticks[0], 6) for a, b in points[2:]]
            y = [round(top - b, 6) for a, b in points[2:]]
            assert len(x) == expected and all(a < b for a, b in zip(x, x[1:]))
            result[name] = dict(x=x, y=y, decade=decade, e=round(c["linewidth"]/2+0.2, 7),
                                seed=1.0, kind="external", height=round(max(y)-min(y), 6))
        return result


if __name__ == "__main__":
    result = extract()
    (HERE / "source" / "met.json").write_bytes((json.dumps(result, indent=2) + "\n").encode())
    for name, row in result.items():
        print(name, len(row["x"]), row["x"][0], row["x"][-1], row["height"], row["decade"], row["e"])

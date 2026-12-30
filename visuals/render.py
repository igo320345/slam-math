"""Render the computed diagrams as Manim scenes."""
from pathlib import Path
import argparse
import re
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[1]
DIGITS = "₀₁₂₃₄₅₆₇₈₉"
SYMBOLS = {"ℓ": r"\ell", "πₚ": r"\pi_p", "πℓ": r"\pi_\ell",
           "η": r"\eta", "d, e": "d,e"}


def formula(label):
    if label.endswith("%)"):
        return r"\text{" + label.replace("%", r"\%") + "}"
    match = re.fullmatch(r"(πℓ|[poℓz])([₀-₉]+)", label)
    if match:
        name, digits = match.groups()
        index = digits.translate(str.maketrans(DIGITS, "0123456789"))
        if name == "πℓ":
            return r"\pi_{\ell_{" + index + "}}"
        return SYMBOLS.get(name, name) + "_{" + index + "}"
    if label in ("b", "y", "p(s)", "p(s | y)"):
        return label.replace("|", r"\mid")
    if label in SYMBOLS:
        return SYMBOLS[label]
    if re.fullmatch(r"-?\d+(\.\d+)?", label):
        return label
    if " " in label and label[0] in "pℓ" and label[1] in DIGITS:
        return r"\,".join(r"\mid" if t == "|" else formula(t) for t in label.split())
    # Keep words and mathematical symbols in the same TeX font family.
    units = {"Density (m⁻¹)": r"\text{Density }(\mathrm{m}^{-1})",
             "Position s (m)": r"\text{Position }s\ (\mathrm{m})",
             "s (m)": r"s\ (\mathrm{m})", "observed y": r"\text{observed }y"}
    if label in units:
        return units[label]
    if label.endswith(" R"):
        return r"\text{" + label.removesuffix(" R") + r"}\quad R"
    for suffix in ("[ Λ | η ]", "[ A | b ]", "[ R | y ]", "Σ", "Λ",
                   "p(s, y)", "p(y | s)", "p(s | y)", "p(s)"):
        if label.endswith(suffix):
            title = label.removesuffix(suffix).strip()
            math = suffix.replace("Λ", r"\Lambda").replace("Σ", r"\Sigma")
            math = math.replace("η", r"\eta").replace("|", r"\mid")
            return r"\text{" + title + r"}\quad " + math
    return r"\text{" + label + "}"


def geometry(source):
    svg = ET.parse(source).getroot()
    _, _, width, height = map(int, svg.attrib["viewBox"].split())
    items = []
    for element in list(svg)[1:]:
        a = element.attrib
        tag = element.tag.split("}")[-1]
        if tag == "text" and not element.text:
            continue
        if tag == "path":
            coords = list(map(float, re.findall(r"-?\d+(?:\.\d+)?", a["d"])))
            points = list(zip(coords[::2], coords[1::2]))
            assert len(points) >= 2 and len(coords) == 2*len(points)
            x, y = points[0]
        elif tag == "circle":
            x, y = float(a["cx"]), float(a["cy"])
        elif tag in ("rect", "text"):
            x, y = float(a["x"]), float(a["y"])
        else:
            raise ValueError(tag)
        items.append((tag, x, y, a, points if tag == "path" else element.text))
    return width, height, items


def read_bayes_trace(source):
    names, factors, steps = [], [], []
    for line in source.with_suffix(".tsv").read_text().splitlines():
        kind, name, *indices = line.split("\t")
        if kind == "node":
            names.append(name)
        elif kind == "factor":
            factors.append((name, list(map(int, indices))))
        elif kind == "step":
            steps.append((int(name), list(map(int, indices))))
    return names, factors, steps


def render(source, dest, animate):
    try:
        import manim as m
    except ModuleNotFoundError as exc:
        if exc.name != "manim":
            raise
        raise SystemExit("Install Manim in the active environment with python3 -m pip install -r visuals/requirements.txt") from exc

    if source.suffix == ".tsv":
        from graph_theory import render_graph
        render_graph(source, dest, animate, formula)
        return

    if animate and source.stem == "bayes_net":
        import bayes_movie, qr_movie
        trace = read_bayes_trace(source)
        bayes_movie.render_movie(source, dest, formula, trace)
        qr_movie.render_movie(source, dest.with_name("sparse_qr.mp4"), formula, trace)
        return

    if animate and source.stem == "etree":
        from etree_movie import render_movie
        render_movie(source, dest, formula)
        return

    width, height, items = geometry(source)
    scale = 1/54
    def point(x, y):
        return [(x-width/2)*scale, (height/2-y)*scale, 0]

    class Diagram(m.Scene):
        def construct(self):
            stages = {}
            labels = {}
            for layer, (tag, x, y, a, value) in enumerate(items):
                color = a.get("stroke", a.get("fill"))
                if tag == "text":
                    tex = formula(value)
                    if value not in labels:
                        labels[value] = m.MathTex(tex)
                    obj = labels[value].copy().set_color(color)
                    size = float(a.get("font-size", 15))
                    obj.scale(2.15*size*scale)
                    if size <= 14 and value != "tail" and obj.width > 16*scale:
                        obj.width = 16*scale
                    anchor = {"start": m.LEFT, "end": m.RIGHT, "middle": m.ORIGIN}
                    obj.move_to(point(x, y-size*0.29), aligned_edge=anchor[a["text-anchor"]])
                elif tag == "path":
                    obj = m.VMobject().set_points_as_corners([point(*p) for p in value])
                    obj.set_stroke(color, float(a["stroke-width"])*1.6)
                    if a.get("fill", "none") != "none":
                        obj.set_fill(a["fill"], 1)
                    dash = a.get("stroke-dasharray", "none")
                    if dash != "none":
                        on, off = map(float, dash.split())
                        count = max(1, round(obj.get_arc_length()/scale/(on+off)))
                        obj = m.DashedVMobject(obj, num_dashes=count, dashed_ratio=on/(on+off))
                else:
                    if tag == "circle":
                        obj = m.Circle(radius=float(a["r"])*scale).move_to(point(x, y))
                    else:
                        w, h = float(a["width"]), float(a["height"])
                        obj = m.Rectangle(width=w*scale, height=h*scale)
                        obj.move_to(point(x+w/2, y+h/2))
                    obj.set_stroke(width=0).set_fill(color, 1)
                obj.set_z_index(layer)
                # Show the inputs before the result, keeping labels above their edges.
                if source.stem in ("probability", "factors"):
                    stage = 1 if color == str(m.ORANGE) else 0
                elif source.stem == "bayes":
                    stage = {str(m.BLUE): 1, str(m.ORANGE): 2, str(m.GREEN): 3}.get(color, 0)
                else:
                    stage = int(x >= width/2)
                    if tag == "rect" and color == str(m.ORANGE):
                        stage = 2
                stages.setdefault(stage, m.VGroup()).add(obj)
            for key in sorted(stages):
                group = stages[key]
                if animate:
                    if source.stem == "bayes" and key > 0:
                        self.play(m.Create(group[0]), m.FadeIn(group[1:]), run_time=1.2)
                    else:
                        self.play(m.FadeIn(group), run_time=0.65)
                    self.wait(1)
                else:
                    self.add(group)
            if animate:
                self.wait(2)

    options = dict(media_dir=str(source.parent.parent/"media"), renderer="cairo",
                   pixel_width=width*3, pixel_height=height*3,
                   frame_width=width*scale, frame_height=height*scale,
                   frame_rate=24, verbosity="WARNING",
                   write_to_movie=animate, save_last_frame=not animate,
                   output_file=source.stem, disable_caching=True)
    with m.tempconfig(options):
        scene = Diagram()
        scene.render()
        if animate:
            movie = Path(scene.renderer.file_writer.movie_file_path)
            dest.write_bytes(movie.read_bytes())
        else:
            dest.write_bytes(Path(scene.renderer.file_writer.image_file_path).read_bytes())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("mode", choices=["figures", "animations"])
    parser.add_argument("names", nargs="*")
    args = parser.parse_args()
    sources = args.directory.resolve()
    examples = {p.stem: p.parent.parent for p in ROOT.glob("0*/examples/*.cpp")}
    def scene_path(name):
        extension = ".tsv" if examples[name].name == "05_graph_theory" else ".svg"
        return sources / (name + extension)

    available = sorted(name for name in examples if scene_path(name).exists())
    for name in args.names or available:
        src = scene_path(name)
        animate = args.mode == "animations"
        out = sources.parent/"animations" if animate else examples[name]/"figures"
        out.mkdir(exist_ok=True)
        dst = out/(name+(".mp4" if animate else ".png"))
        render(src, dst, animate)


if __name__ == "__main__":
    main()

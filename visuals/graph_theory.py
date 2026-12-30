"""Manim views of the vertex, separator and clique traces from Chapter 5."""
from dataclasses import dataclass, field
from functools import lru_cache
from pathlib import Path

import manim as m
import numpy as np

FPS = 12


@dataclass
class Case:
    name: str
    blocks: int
    width: int
    work: int
    edges: set = field(default_factory=set)
    fill: set = field(default_factory=set)
    steps: list = field(default_factory=list)
    cliques: list = field(default_factory=list)
    bags: list = field(default_factory=list)
    overlaps: list = field(default_factory=list)


def read_graph(source, formula):
    names, cases = [], []
    for line in source.read_text().splitlines():
        key, *args = line.split("\t")
        if key == "node":
            names.append(formula(args[0]))
        elif key == "case":
            case = Case(args[0], *map(int, args[1:]))
            cases.append(case)
        elif key == "clique":
            bar = args.index("|")
            case.cliques.append((int(args[0]), bool(int(args[1])),
                                 list(map(int, args[2:bar])), list(map(int, args[bar+1:]))))
        elif key == "bag":
            case.bags.append(list(map(int, args)))
        elif key == "overlap":
            case.overlaps.append(tuple(map(int, args)))
        elif key == "step":
            case.steps.append((int(args[0]), list(map(int, args[1:]))))
        else:
            assert key in ("edge", "fill")
            (case.edges if key == "edge" else case.fill).add(tuple(map(int, args)))
    return names, cases


def point(x, y):
    return np.array([x, y, 0.])


@lru_cache(None)
def glyph(tex):
    return m.MathTex(tex)


def label(tex, x, y, size=30, color=m.WHITE):
    return glyph(tex).copy().scale(size/48).set_color(color).move_to(point(x, y))


def title(text, x, y, size=32, color=m.WHITE):
    return label(r"\text{" + text + "}", x, y, size, color)


def link(a, b, color=m.BLUE, width=2):
    return m.Line(a, b, color=color, stroke_width=width)


def vertex(tex, pos, color=m.BLUE, radius=.21):
    disk = m.Circle(radius, color=color, stroke_width=2, fill_color=m.BLACK, fill_opacity=1)
    return m.VGroup(disk.move_to(pos), label(tex, *pos[:2], radius*113, color))


def pair(i, j):
    return min(i, j), max(i, j)


def save_gif(movie):
    """The diagrams change on whole seconds. Sample each hold at its midpoint."""
    import av
    from PIL import Image

    frames = []
    with av.open(str(movie)) as video:
        for i, frame in enumerate(video.decode(video=0)):
            if i % FPS == FPS // 2:
                image = frame.to_image().resize((1280, 720), Image.Resampling.LANCZOS)
                frames.append(image.convert("P", palette=Image.Palette.ADAPTIVE, colors=96))
    frames[0].save(movie.with_suffix(".gif"), save_all=True, append_images=frames[1:],
                   duration=1000, loop=0)


def render_graph(source, dest, animate, formula):
    names, cases = read_graph(source, formula)
    n = len(names)
    first = next(i for i, v in enumerate(names) if v.startswith("p"))

    def row(vertices):
        return r"\,".join(names[v] for v in vertices)

    def layout(x, y, scale):
        # Raising the middle pose leaves room for a fill edge beneath it.
        return [point(x+(2*i-4)*scale, y+1.25*scale) for i in range(first)] + [
            point(x+(i-5)*scale, y+(-.85+.52*(i % 2))*scale) for i in range(n-first)]

    def graph(c, pos, r, active=None, fill=(), selected=(), pivot=None):
        g = m.VGroup()
        if active is None:
            active = range(n)
        for i, j in sorted(c.edges | set(fill)):
            if i in active and j in active:
                color = m.ORANGE if (i,j) in fill else m.GREEN if (i,j)==(first,n-1) else m.BLUE
                if i in selected and j in selected:
                    color = m.YELLOW
                g.add(link(pos[i], pos[j], color, 3 if color != m.BLUE else 2))
        for i in active:
            color = m.YELLOW if i == pivot else m.GREEN if i in selected else m.BLUE
            g.add(vertex(names[i], pos[i], color, r))
        return g

    def matrix(c, x, y, step, size, highlight=()):
        g = m.VGroup()
        order = [v for v, _ in c.steps]
        for i, (v, S) in enumerate(c.steps):
            h = y + ((n-1)/2-i)*size
            color = m.YELLOW if v in highlight else m.WHITE
            g.add(label(names[v], x-(n/2+.92)*size, h, size*72, color))
            for j in range(i, n):
                w = order[j]
                u = x+(j-(n-1)/2)*size
                occupied = i < step and (w in S or w == v)
                ink = m.ORANGE if pair(v,w) in c.fill else m.BLUE
                g.add(m.Square(size*.86, stroke_width=0, fill_opacity=1,
                               fill_color=ink if occupied else "#20252D").move_to(point(u,h)))
            if v in highlight:
                g.add(m.Rectangle(width=(n-i)*size, height=size, stroke_width=2,
                                  color=m.YELLOW).move_to(point(x+i*size/2,h)))
        return g

    def elimination(k):
        g = m.VGroup()
        for c, y in zip(cases, [2.12,-2.12]):
            pos = layout(-2.3,y-.1,.92)
            order = [v for v,_ in c.steps]
            fill = set()
            for v, S in c.steps[:k]:
                fill.update(pair(i,j) for i in S for j in S if pair(i,j) in c.fill)
            pivot, S = c.steps[k-1]
            g.add(title(c.name,-5.7,y+1.73,34),
                  label(r"R",4.8,y+1.85,26),
                  graph(c,pos,.23,order[k-1:],fill,pivot=pivot),
                  matrix(c,4.8,y-.12,k,.222,[pivot]),
                  label(names[pivot]+r"\mid "+(row(S) or r"\varnothing"),-4.8,y-1.6,31),
                  title(f"Fill edges: {len(fill)}",.75,y-1.6,28,m.ORANGE))
        return g

    def chordal(k):
        g = m.VGroup()
        for idx,c in enumerate(cases[:k]):
            x = 5.18*(idx-1)
            angles = np.linspace(-np.pi*.84,np.pi*1.16,12)[:-1]
            poses = [point(x+1.55*np.cos(a),1.55*np.sin(a)) for a in angles]
            pos = [point(x+2.29*np.cos(a),2.29*np.sin(a)) for a in angles[1::2]] + poses
            g.add(title(c.name,x,3.38,34),graph(c,pos,.185,fill=c.fill if idx==2 else ()),
                  title(["Perfect order exists","Chordless pose cycle",f"{len(c.fill)} fill edges"][idx],
                        x,-3.35,27,[m.BLUE,m.GREEN,m.ORANGE][idx]))
        return g

    def ordering(k):
        g = m.VGroup()
        for i,c in enumerate(cases[:k]):
            x = 5.25*(i-1)
            g.add(title(c.name,x,3.85),matrix(c,x+.16,1.08,n,.282))
            for j,(key,value) in enumerate([("Fill edges",len(c.fill)),("Blocks in",c.blocks),
                                            ("Width",c.width),("Work score",c.work)]):
                y = -1.72-.72*j
                text = label(r"\text{"+key+"}"+(r"\ R" if j==1 else ""),x-1,y,29)
                g.add(text,label(str(value),x+1.45,y,31,m.ORANGE if j==0 else m.WHITE))
        return g

    def clique_tree(k):
        c = cases[0]
        chain = c.cliques[::-1]
        g = m.VGroup(title("Maximal cliques",0,3.95,36))
        selected = set(chain[k-1][2]+chain[k-1][3]) if k<=len(chain) else set()
        pos = layout(0,2.1,1.14)
        g.add(graph(c,pos,.245,fill=c.fill,selected=selected))
        g.add(title("Clique tree",0,.24,34))
        pts = [point((i-4.5)*1.44,-1.03-2.03*(i%2)) for i in range(len(chain))]
        for i,(_,_,F,S) in enumerate(chain[:k]):
            p = pts[i]
            if i:
                mid=(p+pts[i-1])/2
                g.add(link(pts[i-1],p,m.GREY).set_z_index(-1))
                sep=label(row(chain[i-1][3]),*mid[:2],23,m.ORANGE)
                g.add(sep.add_background_rectangle(opacity=1,buff=.055))
            color = m.GREEN if set(F+S)==selected else m.BLUE
            box=m.RoundedRectangle(width=2.5,height=.82,corner_radius=.15,stroke_width=2,
                                   color=color,fill_color=m.BLACK,fill_opacity=1)
            g.add(box.move_to(p),label(row(sorted(F+S)),*p[:2],30,color))
        g.add(title("Shared variables",0,-4.05,25,m.ORANGE))
        return g

    def spanning_tree(k):
        c = cases[1]
        # Focus on the first three pose triangles of the completed loop graph.
        spine = [i for i, bag in enumerate(c.bags) if min(bag) >= first]
        focus = spine[:3]
        left = dict(zip(focus, [point(-6.14, -1.42), point(-4.22, 2.13),
                               point(-2.30, -1.42)]))
        right = {i: point(2.07, 2.60 - 1.49*j) for j, i in enumerate(spine)}
        for a, b, _, chosen in c.overlaps:
            if chosen and (a in spine) != (b in spine):
                parent, leaf = (a, b) if a in spine else (b, a)
                right[leaf] = (right[parent] + point(0, -1.49) if leaf == len(c.bags)-1
                               else right[parent] + point(3.84, 0))

        g = m.VGroup(title("Clique intersections", -4.22, 3.78, 35),
                     title("Maximum-weight spanning tree", 3.94, 3.78, 34))
        for a, b, weight, chosen in c.overlaps:
            if a in left and b in left:
                mid = (left[a] + left[b])/2
                edge = link(left[a], left[b], m.GREEN if chosen else m.ORANGE, 3)
                g.add(edge if chosen else m.DashedVMobject(edge, num_dashes=13))
                g.add(label(str(weight), *mid[:2], 34).add_background_rectangle(opacity=1, buff=.11))
            if chosen and k > 1:
                g.add(link(right[a], right[b], m.GREEN if a in left and b in left else m.GREY, 3))
        for panel in [left, right] if k > 1 else [left]:
            for i, pos in panel.items():
                color = m.BLUE if i in focus else m.GREY_B
                width = 2.93 if panel is left else 3.26
                rect = m.RoundedRectangle(width=width, height=.88, corner_radius=.13,
                                          color=color, stroke_width=2, fill_color=m.BLACK,
                                          fill_opacity=1)
                g.add(rect.move_to(pos), label(row(c.bags[i]), *pos[:2], 31, color))
        g.add(title("Keep", -5.75, -3.22, 29, m.GREEN),
              title("Skip", -2.69, -3.22, 29, m.ORANGE))
        return g

    def box(c, i, pos, color, width, size):
        _,_,F,S=c.cliques[i]
        text=row(F)+(r"\mid "+row(S) if S else "")
        shape=m.RoundedRectangle(width=width,height=.79,corner_radius=.14,color=color,
                                 stroke_width=2,fill_color=m.BLACK,fill_opacity=1)
        return m.VGroup(shape.move_to(pos), label(text,*pos[:2],size,color))

    def bayes_net(c):
        g = m.VGroup(title("Gaussian Bayes net",0,3.55,39))
        pos = layout(0,.15,1.31)
        for v,S in c.steps:
            for parent in S:
                color=m.ORANGE if pair(v,parent) in c.fill else m.BLUE
                g.add(m.Arrow(pos[parent],pos[v],buff=.28,stroke_width=2.2,
                              tip_length=.14,color=color))
        for v in range(n):
            g.add(vertex(names[v],pos[v],m.BLUE,.28))
        g.add(title("Group conditional rows into cliques",0,-3.12,34))
        return g

    def bayes_tree(k):
        c=cases[0]
        if k == 1:
            return bayes_net(c)
        k -= 2
        active=c.cliques[k][2] if k<len(c.cliques) else []
        g=m.VGroup(title("Square root", -5.15,3.9),title("Elimination tree",.45,3.9),
                   title("Bayes tree",5.34,3.9),matrix(c,-4.73,0,n,.32,active))
        order=[v for v,_ in c.steps]
        pos={v:point(.79,2.96-.595*(n-1-v)) for v in range(first,n)}
        for v,S in c.steps[:first]:
            pos[v]=pos[min(S,key=order.index)]+point(-1.54,.22)
        for v,S in c.steps:
            if S:
                g.add(link(pos[v],pos[min(S,key=order.index)],m.GREY))
        for v,p in pos.items():
            g.add(vertex(names[v],p,m.YELLOW if v in active else m.BLUE,.232))
        for i,(parent,_,F,S) in enumerate(c.cliques):
            p=point(5.34,2.85-i*1.44)
            if parent>=0:
                g.add(link(point(5.34,2.85-parent*1.44-.395),p+point(0,.395),m.GREY))
            g.add(box(c,i,p,m.YELLOW if i==k else m.BLUE,4.35,33))
        g.add(label(r"R", -5,-3.53,34),label(r"F\mid S",5.34,-3.87,32))
        if active:
            g.add(label(r"F="+row(active),.3,-3.9,29,m.YELLOW))
        return g

    def locality(k):
        g=m.VGroup()
        for j,c in enumerate(cases):
            x=-4+8*j
            g.add(title(c.name,x,3.96,34))
            if j==0:
                pts=[point(x,2.83-1.36*i) for i in range(5)]
            else:
                pts=[point(x-1.78,2.83-1.36*i) for i in range(4)]
                pts.extend(point(x+1.78,2.83-1.36*i) for i in range(4))
                pts.append(point(x-1.78,2.83-1.36*4))
            for i,(p,_,_,_) in enumerate(c.cliques):
                if p>=0:
                    g.add(link(pts[p],pts[i],m.GREY))
            for i,(_,marked,_,_) in enumerate(c.cliques):
                g.add(box(c,i,pts[i],m.ORANGE if k>1 and marked else m.BLUE,3.15,28))
            count=sum(marked for _,marked,_,_ in c.cliques)
            g.add(title(f"Revisit {count} of {len(pts)} cliques",x,-3.84,30,m.ORANGE))
        g.add(label(r"p_1\longleftrightarrow p_{11}",0,3.97,32,m.GREEN))
        return g

    views={"spanning_tree":(spanning_tree,2),"graph_elimination":(elimination,n),"chordal":(chordal,3),
           "ordering":(ordering,3),"clique_tree":(clique_tree,len(cases[0].cliques)+1),
           "bayes_tree":(bayes_tree,len(cases[0].cliques)+2),"locality":(locality,2)}
    draw,total=views[source.stem]

    class Diagram(m.Scene):
        def construct(self):
            if not animate:
                self.add(draw(1 if draw==elimination else total))
                return
            for k in range(1,total+1):
                self.clear()
                self.add(draw(k))
                self.wait(2 if k in (1,total) or draw==bayes_tree else 1)

    with m.tempconfig(dict(media_dir=str(source.parent.parent/"media"),renderer="cairo",
                           frame_width=16,frame_height=9,pixel_width=1600,pixel_height=900,
                           frame_rate=FPS,verbosity="WARNING",progress_bar="none",
                           output_file=source.stem,write_to_movie=animate,save_last_frame=not animate,
                           disable_caching=True)):
        scene=Diagram()
        scene.render()
        writer=scene.renderer.file_writer
        dest.write_bytes(Path(writer.movie_file_path if animate else writer.image_file_path).read_bytes())
    if animate and source.stem in ("graph_elimination", "clique_tree", "bayes_tree"):
        save_gif(dest)

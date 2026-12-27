"""Replay the factor scopes and QR conditionals exported by bayes_net.cpp."""
from pathlib import Path
import numpy as np
import manim as m


def render_movie(source, dest, formula):
    names, factors, steps = [], [], []
    for line in source.with_suffix(".tsv").read_text().splitlines():
        kind, name, *indices = line.split("\t")
        if kind == "node":
            names.append(name)
        elif kind == "factor":
            factors.append((name, list(map(int, indices))))
        elif kind == "step":
            steps.append((int(name), list(map(int, indices))))

    class Conversion(m.Scene):
        def construct(self):
            first = next(i for i, name in enumerate(names) if name.startswith("p"))
            def point(x,y):
                return np.array([x,y,0.])
            def position(i, saved=False):
                if i < first:
                    return point(-5.12+2.56*i, -3.08 if saved else 2.71)
                return point(-6.4+1.28*(i-first), -1.68 if saved else 1.15)
            def tex(value, pos, size=26, color=m.WHITE):
                return m.MathTex(value,font_size=size,color=color).move_to(pos)
            def node(i, saved=False):
                pos = position(i,saved)
                return m.VGroup(m.Circle(radius=.205,color=m.BLUE,stroke_width=2,
                              fill_color=m.BLACK,fill_opacity=1).move_to(pos),
                              tex(formula(names[i]),pos,24)).set_z_index(4)
            def factor(name, scope, pivot=None):
                points = [position(i) for i in scope]
                center = np.mean(points, axis=0)
                color = m.WHITE
                shift = point(.33,0)
                if pivot is not None:
                    color = m.GREEN
                    center[1] = 2.5 if pivot < first else .52
                    shift = point(.29,.06)
                elif len(scope)==1:
                    if scope[0]<first:
                        center += point(0,.61)
                    elif name.startswith("π"):
                        center += point(-.8,0)
                        shift = point(0,.28)
                    else:
                        center += point(0,-.58)
                elif name.startswith("o"):
                    color, shift = m.BLUE, point(0,-.26)
                else:
                    color = m.ORANGE
                    shift = point(.26 if center[0]>=points[0][0] else -.26,0)
                square = m.Square(side_length=.14,stroke_width=0,fill_color=color,
                                  fill_opacity=1).move_to(center)
                return m.VGroup(*(m.Line(p,center,color=color,stroke_width=1.6) for p in points),
                                square,tex(name if pivot is not None else formula(name),center+shift,19,color))
            def arrow(k,j):
                a,b = position(k,True),position(j,True)
                if j>=first and k>j+1:
                    bend = (a+b)/2+point(0,.64)
                    return m.VGroup(m.Line(a,bend,color=m.ORANGE,stroke_width=2),
                                    m.Arrow(bend,b,buff=0,tip_length=.14,stroke_width=2,
                                            color=m.ORANGE).put_start_and_end_on(bend,b+.215*(bend-b)/np.linalg.norm(bend-b)))
                return m.Arrow(a,b,buff=.215,color=m.BLUE,stroke_width=2,tip_length=.135)

            top = [node(i) for i in range(len(names))]
            bottom = [node(i,True) for i in range(len(names))]
            active = [(scope,factor(name,scope)) for name,scope in factors]
            self.add(tex(r"\text{Active factor graph}",point(0,4),33),
                     tex(r"\text{Posterior Bayes net}",point(0,-.49),33),
                     m.Line(point(-7.5,.07),point(7.5,.07),color=m.GREY_D),
                     *top,*(obj for _,obj in active))
            for obj in bottom:
                self.add(obj.copy().set_opacity(.27).set_z_index(1))
            status = tex(r"\text{Choose a variable and gather its adjacent factors.}",point(0,-3.93),28)
            self.add(status)
            self.wait(1.7)
            for j,parents in steps:
                local = [obj for scope,obj in active if j in scope]
                active = [(scope,obj) for scope,obj in active if j not in scope]
                rings = m.VGroup(*(m.Circle(radius=.27,color=m.YELLOW,stroke_width=2)
                                   .move_to(position(k)) for k in [j]+parents))
                v = formula(names[j])
                s = ",".join(formula(names[k]) for k in parents)
                conditional = "p("+v+(r"\mid "+s if parents else "")+")"
                self.remove(status)
                status = tex(r"\text{Eliminate }"+v+r"\qquad\text{Save }"+conditional+
                             (r"\qquad\text{Return }\tau("+s+")" if parents else r"\qquad\text{Root density}"),
                             point(0,-3.93),28)
                self.add(status,rings)
                self.play(*(obj.animate.set_color(m.YELLOW) for obj in local),run_time=.3)
                self.wait(1.4 if j in (0,first) else .25)
                self.remove(rings)
                self.play(*(m.FadeOut(obj) for obj in local),
                          m.ReplacementTransform(top[j],bottom[j]),run_time=.7 if j==0 else .38)
                additions = [arrow(k,j) for k in parents]
                if parents:
                    message = factor(r"\tau",parents,j)
                    active.append((parents,message))
                    additions.append(message)
                    self.play(*(m.FadeIn(obj) for obj in additions),run_time=.35)
                if j==0:
                    self.wait(2.4)
                else:
                    self.wait(.65 if j==first else .28)
            self.remove(status)
            self.add(tex(r"\text{All 16 unknowns are now represented by saved conditionals.}",point(0,-3.93),27))
            self.add(tex(r"p(u\mid z)=\prod_{j=1}^{N}p(u_j\mid s_j,z)",point(0,2.4),42))
            self.add(tex(r"\text{Back substitution starts at }p_{11}\text{ and follows the arrows.}",point(0,1.22),29))
            self.play(m.Indicate(bottom[-1],color=m.YELLOW),run_time=1)
            self.wait(2.5)

    with m.tempconfig(dict(media_dir=str(source.parent.parent/"media"),renderer="cairo",
                           pixel_width=1440,pixel_height=810,frame_width=16,frame_height=9,
                           frame_rate=20,verbosity="WARNING",disable_caching=True,
                           output_file="factor_to_bayes",write_to_movie=True)):
        scene = Conversion()
        scene.render()
        dest.write_bytes(Path(scene.renderer.file_writer.movie_file_path).read_bytes())

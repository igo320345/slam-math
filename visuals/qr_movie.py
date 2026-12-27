"""Animate block updates from the same C++ trace as the posterior Bayes net."""
from pathlib import Path
import manim as m
import numpy as np


def render_movie(source, dest, formula):
    names, rows, steps = [], [], []
    for line in source.with_suffix(".tsv").read_text().splitlines():
        kind, name, *values = line.split("\t")
        if kind == "node":
            names.append(name)
        elif kind == "factor":
            rows.append((formula(name),set(map(int,values))))
        elif kind == "step":
            steps.append((int(name),set(map(int,values))))

    def information():
        return {(i,j) for _,scope in rows for i in scope for j in scope}

    class BlockQR(m.Scene):
        def construct(self):
            n = len(names)
            def label(tex,x,y,size=23,color=m.WHITE):
                return m.MathTex(tex,font_size=size,color=color).move_to([x,y,0])

            def pos(panel,i,j):
                return np.array([-7.22+5.25*panel+.264*j,
                                 (2.65-.186*i) if panel==0 else (1.84-.264*i),0])

            def block(panel,i,j,color):
                return m.Rectangle(width=.236,height=.155 if panel==0 else .236,
                                   stroke_width=0,fill_opacity=1,fill_color=color).move_to(pos(panel,i,j))

            for panel,title in enumerate((r"\text{Active rows of } A",r"\text{Active information }\Lambda",
                                           r"\text{Saved rows of } R")):
                self.add(label(title,pos(panel,0,7.5)[0],3.88,29))
                for j,name in enumerate(names):
                    self.add(label(formula(name),pos(panel,0,j)[0],pos(panel,0,j)[1]+.37,17))
                for i in range(len(rows) if panel==0 else n):
                    if panel:
                        self.add(label(formula(names[i]),pos(panel,i,0)[0]-.36,pos(panel,i,0)[1],17))
                    for j in range(n):
                        self.add(block(panel,i,j,"#1b2027"))
            for x,text,color in [(-5.4,"Gather",m.YELLOW),(-1.9,"Separator update",m.GREEN),
                                 (2.1,"New fill",m.ORANGE),(5.4,"Saved row",m.BLUE)]:
                self.add(label(r"\text{"+text+"}",x,-4.05,24,color))

            original = information()
            saved = set()
            def frame(local, pivot, updated, fresh):
                group = m.VGroup()
                for i,(name,scope) in enumerate(rows):
                    if not scope:
                        continue
                    color = m.YELLOW if i in local else m.GREEN if i==fresh else m.BLUE
                    group.add(label(name,-7.65,pos(0,i,0)[1],15,color))
                    for j in scope:
                        group.add(block(0,i,j,color))
                for i,j in information():
                    color = m.BLUE
                    if i==pivot or j==pivot:
                        color = m.YELLOW
                    elif (i,j) not in original:
                        color = m.ORANGE
                    elif i in updated and j in updated:
                        color = m.GREEN
                    group.add(block(1,i,j,color))
                for i,j in saved:
                    group.add(block(2,i,j,m.BLUE if (i,j) in original else m.ORANGE))
                return group

            current = frame(set(),None,set(),None)
            self.add(current)
            self.wait(1)
            for k,separator in steps:
                local = [i for i,(_,scope) in enumerate(rows) if k in scope]
                assert set.union(*(rows[i][1] for i in local)) == separator | {k}
                var = formula(names[k])
                caption = label(r"\text{Gather the factors containing }"+var,2.4,-3.14,27)
                self.remove(current)
                current = frame(local,k,set(),None)
                self.add(current,caption)
                self.wait(1.65 if k in (0,5) else .75)
                self.remove(caption)
                for i in local:
                    rows[i] = ("",set())
                fresh = local[0]
                rows[fresh] = (r"\tau_{"+str(k+1)+"}",separator)
                saved.update((k,j) for j in separator | {k})
                after = frame([],None,separator,fresh)
                text = r"\text{Save the row for }"+var
                if separator:
                    text += r"\quad\text{and pass }\tau_{"+str(k+1)+"}"
                else:
                    text += r"\quad\text{(root density)}"
                caption = label(text,2.4,-3.14,27)
                focus = m.Rectangle(width=4.26,height=.29,color=m.WHITE,stroke_width=1.6)
                focus.move_to(pos(2,k,7.5))
                self.remove(current)
                self.add(after,caption)
                self.play(m.Create(focus),run_time=.3)
                self.wait(1.65 if k in (0,5) else .65)
                self.remove(focus,caption)
                current = after
            self.add(label(r"R^\top R=\Lambda_{\mathrm{original}}",2.4,-3.14,32))
            self.wait(2)

    with m.tempconfig(dict(media_dir=str(source.parent.parent/"media"),renderer="cairo",
                           pixel_width=1600,pixel_height=900,frame_width=16,frame_height=9,
                           frame_rate=20,verbosity="WARNING",disable_caching=True,
                           output_file="sparse_qr",write_to_movie=True)):
        scene = BlockQR()
        scene.render()
        dest.write_bytes(Path(scene.renderer.file_writer.movie_file_path).read_bytes())

"""Show one elimination reach in detail using the C++ traversal events."""
from collections import defaultdict
from pathlib import Path

import manim as m
import numpy as np


def read_trace(path):
    orders = []
    for line in path.read_text().splitlines():
        kind, *values = line.split("\t")
        if kind == "order":
            order = dict(title=values[0], labels=[], parents=[], inputs=set(), events=defaultdict(list))
            orders.append(order)
        elif kind == "node":
            order["labels"].append(values[0])
            order["parents"].append(int(values[1]))
        elif kind == "input":
            order["inputs"].add(tuple(map(int, values)))
        else:
            column, row = map(int, values)
            order["events"][column].append((kind, row))
    return orders


def render_movie(source, dest, formula):
    orders = read_trace(source.with_suffix(".tsv"))

    class Reach(m.Scene):
        def construct(self):
            for order in orders:
                self.show_order(order)
                self.clear()

        def show_order(self, order):
            def label(text, x, y, size=27, color=m.WHITE):
                return m.MathTex(formula(text), font_size=size, color=color).move_to([x,y,0])

            names, parents = order["labels"], order["parents"]
            n = len(names)
            target = names.index("p₃")
            self.add(label(order["title"],0,4,42))
            grid = .257

            def point(left,i,j):
                return [left+j*grid,2.1-i*grid,0]

            def square(left,i,j,color):
                return m.Square(side_length=grid*.86,stroke_width=0,fill_color=color,
                                fill_opacity=1).move_to(point(left,i,j))

            left, right = -7.25, 3.14
            for origin,title in [(left,"Information matrix"),(right,"Predicted R")]:
                self.add(label(title,origin+1.9,3.10,30))
                for i in range(n):
                    self.add(label(names[i],origin-.35,point(origin,i,0)[1],17))
                    self.add(label(names[i],point(origin,0,i)[0],2.52,17))
                    for j in range(n):
                        color = m.BLUE if origin==left and (i,j) in order["inputs"] else "#24282d"
                        self.add(square(origin,i,j,color))
            self.add(label("Elimination tree",0,3.10,30))
            depth = [0]*n
            slots = defaultdict(int)
            for i in reversed(range(n)):
                if parents[i]>=0:
                    depth[i] = depth[parents[i]]+1
            points = []
            for level in depth:
                x = (slots[level]-(depth.count(level)-1)/2)*1.25
                points.append(np.array([x,2.46-level*.30,0]))
                slots[level] += 1
            nodes = []
            for i,pos in enumerate(points):
                node = m.VGroup(m.Dot(pos,radius=.14,color="#22323b"),
                                label(names[i],*pos[:2],size=19)).set_z_index(2)
                nodes.append(node)
            status = label("Scan the upper triangle and attach earlier roots",0,-3.35)
            self.add(status)
            cursor = m.Rectangle(width=grid,height=n*grid,color=m.GREEN,stroke_width=2)
            for j in range(n):
                cursor.move_to(point(left,(n-1)/2,j))
                self.add(cursor,nodes[j])
                for i,parent in enumerate(parents):
                    if parent==j:
                        self.add(m.Line(points[i],points[j],color=m.BLUE,stroke_width=2))
                self.wait(.20)
            cursor.move_to(point(left,(n-1)/2,target))
            self.remove(status)
            self.add(square(right,target,target,m.GREEN))
            status = label("Mark the target diagonal and start each path at a cyan input",0,-3.35)
            self.add(status)
            self.wait(1.2)
            last = None
            markers = m.VGroup()
            for kind,row in order["events"][target]:
                self.remove(status,markers)
                markers = m.VGroup()
                if kind=="seed":
                    markers.add(m.Square(side_length=grid,color=m.GREEN,stroke_width=3)
                                .move_to(point(left,row,target)))
                    text = "Start at an occupied input block"
                    last = None
                else:
                    if last is not None and last!=row:
                        self.add(m.Line(points[last],points[row],color=m.YELLOW,stroke_width=4))
                    if kind=="stop":
                        text = "Already marked. Stop this path."
                    else:
                        fill = (row,target) not in order["inputs"]
                        self.add(square(right,row,target,m.ORANGE if fill else m.BLUE))
                        text = "New fill block" if fill else "Mark this row in the factor column"
                    last = row
                markers.add(m.Circle(radius=.17,color=m.YELLOW,stroke_width=3).move_to(points[row]))
                status = label(text,0,-3.35)
                self.add(markers,status)
                self.wait(.85)
            self.remove(markers,status,cursor)
            fills = 0
            for j in range(n):
                self.add(square(right,j,j,m.BLUE))
                for kind,i in order["events"][j]:
                    if kind=="visit":
                        fill = (i,j) not in order["inputs"]
                        fills += int(fill)
                        self.add(square(right,i,j,m.ORANGE if fill else m.BLUE))
            self.add(label(f"Reach over all columns gives {fills} fill blocks",0,-3.35))
            self.wait(2)

    with m.tempconfig(dict(media_dir=str(source.parent.parent/"media"),renderer="cairo",
                           pixel_width=1440,pixel_height=810,frame_width=16,frame_height=9,
                           frame_rate=20,verbosity="WARNING",disable_caching=True,
                           output_file="elimination_reach",write_to_movie=True)):
        scene = Reach()
        scene.render()
        dest.write_bytes(Path(scene.renderer.file_writer.movie_file_path).read_bytes())

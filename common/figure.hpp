#pragma once
#include "problem.hpp"
#include <fstream>
#include <string>

struct Figure {
    std::ofstream out;
    Figure(int argc, char** argv, int width, int height) {
        if (argc < 2) return;
        out.exceptions(std::ios::failbit | std::ios::badbit);
        out.open(argv[1]);
        out << "<svg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 " << width << " " << height
            << "' font-family='sans-serif' font-size='14'><rect width='100%' height='100%' fill='#f5f8fc'/>";
    }
    void label(double x,double y,std::string s) {
        out << "<text x='"<<x<<"' y='"<<y<<"' fill='#183352'>"<<s<<"</text>";
    }
    void line(double x,double y,double u,double v,std::string color="#22669b") {
        out<<"<path d='M"<<x<<" "<<y<<" L"<<u<<" "<<v<<"' stroke='"<<color<<"' stroke-width='2'/>";
    }
    void matrix(int x,std::string title,const MatrixXd& m,const MatrixXd& original={}) {
        label(x,24,title);
        for(int i=0;i<m.rows();++i) for(int j=0;j<m.cols();++j) {
            bool fill = original.size() && std::abs(original(i,j))<1e-10;
            auto color = std::abs(m(i,j))<1e-10 ? "#dfe7ef" : fill ? "#e57829" : "#22669b";
            out<<"<rect x='"<<x+22*j<<"' y='"<<40+22*i
               <<"' width='19' height='19' rx='3' fill='"<<color<<"'/>";
        }
    }
    void finish() {
        if(out.is_open()) { out<<"</svg>\n"; out.close(); }
    }
};

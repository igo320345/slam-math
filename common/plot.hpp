#pragma once
#include "problem.hpp"
#include <fstream>
#include <iomanip>
#include <string>

constexpr auto blue = "#58C4DD";
constexpr auto orange = "#FF862F";
constexpr auto teal = "#83C167";
constexpr auto ink = "#FFFFFF";

// Coordinates are in SVG points. Each curve is one continuous path.
struct Plot {
    std::ofstream out;
    Plot(int argc, char** argv, int height) {
        if (argc < 2) {
            return;
        }
        out.exceptions(std::ios::failbit | std::ios::badbit);
        out.open(argv[1]);
        out << std::fixed << std::setprecision(2)
            << "<svg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 760 " << height
            << "' font-size='15'>"
            << "<rect width='760' height='" << height << "' fill='#000000'/>";
    }
    void text(double x, double y, std::string s, std::string anchor = "middle",
              std::string color = ink, int size = 15) {
        out << "<text x='" << x << "' y='" << y << "' text-anchor='" << anchor << "' fill='"
            << color << "' font-size='" << size << "'>" << s << "</text>\n";
    }
    void line(double x, double y, double u, double v, std::string color = ink, double width = 1,
              std::string dash = "none") {
        out << "<path d='M" << x << " " << y << " L" << u << " " << v << "' stroke='" << color
            << "' stroke-width='" << width << "' stroke-dasharray='" << dash << "'/>";
    }
    void dot(double x, double y, double r, std::string color) {
        out << "<circle cx='" << x << "' cy='" << y << "' r='" << r << "' fill='" << color << "'/>";
    }
    template <class X, class Y>
    void path(X x, Y y, std::string color, std::string dash = "none", std::string fill = "none") {
        out << "<path stroke='" << color << "' stroke-width='2.4' stroke-dasharray='" << dash
            << "' fill='" << fill << "' d='";
        for (int i = 0; i <= 300; i++) {
            out << (i ? "L" : "M") << x(i / 300.) << " " << y(i / 300.);
        }
        out << "'/>\n";
    }
    void finish() {
        if (out.is_open()) {
            out << "</svg>\n";
            out.close();
        }
    }
};

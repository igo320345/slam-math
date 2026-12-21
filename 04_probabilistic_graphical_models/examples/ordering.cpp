#include "block_order.hpp"

// Follow the same Schur update under two pivot choices.
void compare(Plot& plot, const MatrixXd& Lambda, bool greedy) {
    using namespace figures;
    const Trace trace = eliminate(pattern(Lambda,states,states),greedy);
    const BlockOrder order(states,trace.order);
    const MatrixXd original = order.P*Lambda*order.P.transpose();
    MatrixXd current = original;
    int offset = 0;
    for (int step=0; step<2; ++step) {
        const int width = order.labels[step].size;
        const int n = current.rows()-width;
        const MatrixXd D = current.topLeftCorner(width,width);
        const MatrixXd B = current.topRightCorner(width,n);
        const MatrixXd S = current.bottomRightCorner(n,n)-B.transpose()*D.llt().solve(B);
        current = S;
        offset += width;
        const Blocks rest(order.labels.begin()+step+1,order.labels.end());
        const MatrixXd before = original.bottomRightCorner(n,n);
        const MatrixXd added = pattern(S,rest,rest)-pattern(before,rest,rest);
        std::cout << "After " << order.labels[step].label << ": "
                  << added.cwiseMax(0).sum()/2 << " new pairs still present\n";
    }
    const MatrixXd R = original.llt().matrixU();
    const auto tail = R.bottomRightCorner(original.rows()-offset,original.cols()-offset);
    check((tail.transpose()*tail).isApprox(current), "two-step Cholesky update");
    const Blocks rest(order.labels.begin()+2,order.labels.end());
    if (plot.out.is_open())
        panel(plot,greedy?414:38,greedy?"(b)   Minimum degree":"(a)   Landmarks first",
              current,rest,rest,"",original.bottomRightCorner(current.rows(),current.cols()),
              Highlight::NewBlocks);
}

int main(int argc, char** argv) {
    Plot plot(argc,argv,320);
    const Problem data;
    compare(plot,data.Lambda(),false);
    compare(plot,data.Lambda(),true);
    plot.finish();
}

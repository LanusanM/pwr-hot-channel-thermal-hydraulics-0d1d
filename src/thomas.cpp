#include <vector>
#include <cmath>
#include "constantes.hpp"
#include "thomas.hpp"


std::vector<double> thomas(const std::vector<double>& a, const std::vector<double>& b, const std::vector<double>& c, const std::vector<double>& d){
    int N = b.size();

    std::vector<double> cp(N);
    std::vector<double> dp(N);
    cp[0] = c[0] / b[0];
    dp[0] = d[0] / b[0];

    for (int i = 1; i<N; i++ ){
        double m  = b[i] - a[i] * cp[i-1];
        cp[i] = c[i] / m;
        dp[i] = (d[i] - a[i] * dp[i-1]) / m;
    }

    std::vector<double> x(N);
    x[N-1] = dp[N-1];
    for (int i = N - 2; i >= 0; i--){
        x[i] = dp[i] - cp[i] * x[i+1];
    }    

    return x;
}


                           
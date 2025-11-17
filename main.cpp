#include <bits/stdc++.h>
using namespace std;

using Mat = array<array<double,3>,3>;

Mat I3() {
    Mat I{};
    for(int i=0;i<3;i++)
        for(int j=0;j<3;j++)
            I[i][j] = (i==j ? 1.0 : 0.0);
    return I;
}

void printMat(const Mat& M, const string& title="", int width=10, int prec=6){
    if(!title.empty()) cout << title << "\n";
    cout.setf(std::ios::fixed);
    cout << setprecision(prec);
    for(int i=0;i<3;i++){
        for(int j=0;j<3;j++) cout << setw(width) << M[i][j] << " ";
        cout << "\n";
    }
}

Mat mult(const Mat& A, const Mat& B){
    Mat C{};
    for(int i=0;i<3;i++)
        for(int j=0;j<3;j++){
            double s=0;
            for(int k=0;k<3;k++) s += A[i][k]*B[k][j];
            C[i][j]=s;
        }
    return C;
}

Mat transpose(const Mat& A){
    Mat T{};
    for(int i=0;i<3;i++)
        for(int j=0;j<3;j++)
            T[i][j] = A[j][i];
    return T;
}

double offdiag_norm2(const Mat& A){
    double s=0;
    for(int i=0;i<3;i++)
        for(int j=0;j<3;j++)
            if(i!=j) s += A[i][j]*A[i][j];
    return s;
}

pair<int,int> argmax_offdiag(const Mat& A){
    int bi=0, bj=1;
    double best = fabs(A[0][1]);
    for(int i=0;i<3;i++)
        for(int j=i+1;j<3;j++){
            double v=fabs(A[i][j]);
            if(v>best){best=v; bi=i; bj=j;}
        }
    return {bi,bj};
}

Mat rotation_U(int i, int j, double phi){
    Mat U = I3();
    double c = cos(phi), s = sin(phi);
    U[i][i]= c; U[i][j]= s;
    U[j][i]=-s; U[j][j]= c;
    return U;
}

int main(){
    ios::sync_with_stdio(false);
    cin.tie(nullptr);

    Mat A {{
        {1.7, 0.4, 2.8},
        {0.4, 3.2, 1.2},
        {2.8, 1.2, 0.5}
    }};
    const double eps = 0.1;
    const int MAX_ITERS = 200;

    cout << fixed << setprecision(6);
    printMat(A, "Initial matrix A:");

    Mat U_total = I3();

    int iter=0;
    while(true){
        double tA = offdiag_norm2(A);
        cout << "\n-----------------------------\n";
        cout << "Iteration " << (++iter) << "\n";
        cout << "t(A) = " << tA << "\n";

        auto [i,j] = argmax_offdiag(A);
        double aii=A[i][i], ajj=A[j][j], aij=A[i][j];

        cout << "Max |a_ij| off-diagonal: |a["<< (i+1) << ","<< (j+1)
             << "]| = " << fabs(aij) << "\n";

        double phi = 0.5 * atan2(2.0*aij, aii - ajj);
        double phi_deg = phi * 180.0 / M_PI;
        cout << "Rotation angle φ (radians)  = " << phi << "\n";
        cout << "Rotation angle φ (degrees)  = " << phi_deg << "\n";

        Mat Uk = rotation_U(i,j,phi);
        printMat(Uk, "Rotation matrix U_k:");

        Mat A1 = mult( mult(Uk, A), transpose(Uk) );
        printMat(A1, "New matrix A:");

        double tA1 = offdiag_norm2(A1);
        cout << "\n🔹 Stopping condition check:\n";
        cout << "t(A_(k+1)) = " << tA1
             << "  ≤ ε = " << eps
             << "  → " << (tA1<=eps ? "YES" : "NO") << "\n";

        if(tA1 <= eps || iter > MAX_ITERS){
            A = A1;
            break;
        }

        U_total = mult(Uk, U_total);
        A = A1;
    }

    cout << "\n=== FINAL RESULT ===\n";
    cout << "Final t(A) = " << offdiag_norm2(A)
         << " ≤ eps = " << eps << "\n\n";

    cout << "Approximate eigenvalues (diagonal elements of A):\n";
    for(int i=0;i<3;i++)
        cout << "λ_"<<(i+1)<<" ≈ "<< A[i][i] << "\n";


    return 0;
}

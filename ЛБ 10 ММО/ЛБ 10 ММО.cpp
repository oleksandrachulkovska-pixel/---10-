#include <iostream>
#include <vector>
#include <cmath>
#include <iomanip>

#ifdef _WIN32
#include <windows.h>
#endif

using namespace std;

const int N = 4;

// 1. Метод Гаусса (з вибором головного елемента по стовпцю)
vector<double> solveGauss(vector<vector<double>> A, vector<double> b) {
    for (int k = 0; k < N; k++) {
        int maxRow = k;
        for (int i = k + 1; i < N; i++) {
            if (fabs(A[i][k]) > fabs(A[maxRow][k])) {
                maxRow = i;
            }
        }
        swap(A[k], A[maxRow]);
        swap(b[k], b[maxRow]);

        for (int i = k + 1; i < N; i++) {
            double factor = A[i][k] / A[k][k];
            for (int j = k; j < N; j++) {
                A[i][j] -= factor * A[k][j];
            }
            b[i] -= factor * b[k];
        }
    }

    vector<double> x(N, 0.0);
    for (int i = N - 1; i >= 0; i--) {
        double sum = 0.0;
        for (int j = i + 1; j < N; j++) {
            sum += A[i][j] * x[j];
        }
        x[i] = (b[i] - sum) / A[i][i];
    }
    return x;
}

// 2. Метод простої ітерації (Якобі)
vector<double> solveJacobi(const vector<vector<double>>& A, const vector<double>& b, double eps, int& iters) {
    vector<double> x(N, 0.0), x_new(N, 0.0);
    iters = 0;
    double diff;

    cout << "\n=== 2. Метод простої ітерації (Якобі) ===\n";
    cout << left << setw(5) << "k"
        << setw(13) << "x1"
        << setw(13) << "x2"
        << setw(13) << "x3"
        << setw(13) << "x4"
        << "Похибка\n";

    do {
        iters++;
        diff = 0.0;
        for (int i = 0; i < N; i++) {
            double sum = 0.0;
            for (int j = 0; j < N; j++) {
                if (i != j) sum += A[i][j] * x[j];
            }
            x_new[i] = (b[i] - sum) / A[i][i];
            diff = max(diff, fabs(x_new[i] - x[i]));
        }
        x = x_new;

        cout << left << setw(5) << iters
            << setw(13) << x[0]
            << setw(13) << x[1]
            << setw(13) << x[2]
            << setw(13) << x[3]
            << diff << "\n";

    } while (diff >= eps);

    return x;
}

// 3. Метод Зейделя
vector<double> solveSeidel(const vector<vector<double>>& A, const vector<double>& b, double eps, int& iters) {
    vector<double> x(N, 0.0);
    iters = 0;
    double diff;

    cout << "\n=== 3. Метод Зейделя ===\n";
    cout << left << setw(5) << "k"
        << setw(13) << "x1"
        << setw(13) << "x2"
        << setw(13) << "x3"
        << setw(13) << "x4"
        << "Похибка\n";

    do {
        iters++;
        diff = 0.0;
        for (int i = 0; i < N; i++) {
            double old_xi = x[i];
            double sum = 0.0;
            for (int j = 0; j < N; j++) {
                if (i != j) sum += A[i][j] * x[j];
            }
            x[i] = (b[i] - sum) / A[i][i];
            diff = max(diff, fabs(x[i] - old_xi));
        }

        cout << left << setw(5) << iters
            << setw(13) << x[0]
            << setw(13) << x[1]
            << setw(13) << x[2]
            << setw(13) << x[3]
            << diff << "\n";

    } while (diff >= eps);

    return x;
}

int main() {
#ifdef _WIN32
    SetConsoleOutputCP(65001);
    SetConsoleCP(65001);
#endif

    // Матриця коефіцієнтів A та вектор вільних членів b
    vector<vector<double>> A = {
        { 10.0,  2.0, -1.0,  1.0 },
        { -2.0, 12.0,  3.0, -2.0 },
        { 1.0, -3.0, 15.0,  2.0 },
        { 2.0,  1.0, -2.0, 14.0 }
    };
    vector<double> b = { 18.0, 13.0, -14.0, 48.0 };
    double eps = 1e-4;

    cout << fixed << setprecision(6);
    cout << "Розв'язання СЛАР (4x4) трьома методами (точність eps = " << eps << ")\n\n";

    // 1. Метод Гаусса
    vector<double> resGauss = solveGauss(A, b);
    cout << "=== 1. Метод Гаусса ===\n";
    for (int i = 0; i < N; i++) {
        cout << "x" << i + 1 << " = " << resGauss[i] << "\n";
    }

    // 2. Метод Якобі
    int iterJacobi = 0;
    vector<double> resJacobi = solveJacobi(A, b, eps, iterJacobi);
    cout << "Кількість ітерацій (Якобі): " << iterJacobi << "\n";

    // 3. Метод Зейделя
    int iterSeidel = 0;
    vector<double> resSeidel = solveSeidel(A, b, eps, iterSeidel);
    cout << "Кількість ітерацій (Зейделя): " << iterSeidel << "\n";

    return 0;
}

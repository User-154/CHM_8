#include <iostream>
#include <vector>
#include <fstream>
#include <cmath>

using namespace std;

// Параметры модели Лотки-Вольтерры для тигр-олень
struct Params {
    double alpha; // рождаемость жертв
    double beta;  // эффективность охоты
    double gamma; // смертность хищников
    double delta; // воспроизводство хищников
};

// Система уравнений Лотки-Вольтерры
void lotkaVolterra(double t, const vector<double>& u, vector<double>& du, const Params& p) {
    double x = u[0]; // жертвы
    double y = u[1]; // хищники

    du[0] = (p.alpha - p.beta * y) * x;
    du[1] = (-p.gamma + p.delta * x) * y;
}

// 1. Явный метод Эйлера (первый порядок)
void eulerMethod(const Params& p, double t0, double t_end, double h,
    const vector<double>& u0, vector<double>& t, vector<vector<double>>& u) {
    int n = static_cast<int>((t_end - t0) / h) + 1;
    t.resize(n);
    u.resize(n, vector<double>(2));

    t[0] = t0;
    u[0] = u0;

    vector<double> du(2);

    for (int i = 0; i < n - 1; i++) {
        lotkaVolterra(t[i], u[i], du, p);

        u[i + 1][0] = u[i][0] + h * du[0];
        u[i + 1][1] = u[i][1] + h * du[1];
        t[i + 1] = t[i] + h;
    }
}

// 2. Метод Рунге-Кутты 4-го порядка
void rungeKutta4(const Params& p, double t0, double t_end, double h,
    const vector<double>& u0, vector<double>& t, vector<vector<double>>& u) {
    int n = static_cast<int>((t_end - t0) / h) + 1;
    t.resize(n);
    u.resize(n, vector<double>(2));

    t[0] = t0;
    u[0] = u0;

    vector<double> k1(2), k2(2), k3(2), k4(2);
    vector<double> temp(2);

    for (int i = 0; i < n - 1; i++) {
        // k1
        lotkaVolterra(t[i], u[i], k1, p);

        // k2
        temp[0] = u[i][0] + h / 2 * k1[0];
        temp[1] = u[i][1] + h / 2 * k1[1];
        lotkaVolterra(t[i] + h / 2, temp, k2, p);

        // k3
        temp[0] = u[i][0] + h / 2 * k2[0];
        temp[1] = u[i][1] + h / 2 * k2[1];
        lotkaVolterra(t[i] + h / 2, temp, k3, p);

        // k4
        temp[0] = u[i][0] + h * k3[0];
        temp[1] = u[i][1] + h * k3[1];
        lotkaVolterra(t[i] + h, temp, k4, p);

        // Следующее значение
        u[i + 1][0] = u[i][0] + h / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]);
        u[i + 1][1] = u[i][1] + h / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1]);
        t[i + 1] = t[i] + h;
    }
}

// Функция для записи результатов в файл
void writeToFile(const string& filename, const vector<double>& t,
    const vector<vector<double>>& u, const string& method) {
    ofstream file(filename);
    if (!file.is_open()) {
        cerr << "Ошибка открытия файла: " << filename << endl;
        return;
    }

    file << "Время,Жертвы(" << method << "),Хищники(" << method << ")\n";
    for (size_t i = 0; i < t.size(); i++) {
        file << t[i] << "," << u[i][0] << "," << u[i][1] << "\n";
    }
    file.close();
    cout << "Данные записаны в файл: " << filename << endl;
}

// Функция для вычисления ошибки относительно аналитического равновесия
void calculateError(const vector<vector<double>>& u, double x_eq, double y_eq,
    double& avg_error_x, double& avg_error_y) {
    avg_error_x = 0;
    avg_error_y = 0;
    int n = u.size();

    int start = n / 10;

    for (int i = start; i < n; i++) {
        avg_error_x += fabs(u[i][0] - x_eq);
        avg_error_y += fabs(u[i][1] - y_eq);
    }

    avg_error_x /= (n - start);
    avg_error_y /= (n - start);
}

int main() {
    setlocale(LC_ALL, "RU");

    // Параметры для модели "Тигр-Олень"
    Params params_tiger_deer;
    params_tiger_deer.alpha = 0.3;   // рождаемость оленей
    params_tiger_deer.beta = 0.15;   // эффективность охоты тигра
    params_tiger_deer.gamma = 0.25;  // смертность тигров
    params_tiger_deer.delta = 0.005; // воспроизводство тигров

    // Равновесные значения
    double x_eq = params_tiger_deer.gamma / params_tiger_deer.delta; // 50
    double y_eq = params_tiger_deer.alpha / params_tiger_deer.beta;  // 2

    cout << "Равновесные значения:" << endl;
    cout << "x_eq (олени) = " << x_eq << endl;
    cout << "y_eq (тигры) = " << y_eq << endl;
    cout << endl;

    // Начальные условия
    double t0 = 0.0;
    double t_end = 100.0;
    double h = 0.001;

    // Два варианта начальных условий
    vector<double> u0_case1 = { 30.0, 2.0 };  // x0 > y0 (оленей больше)
    vector<double> u0_case2 = { 5.0, 7.0 };  // x0 < y0 (тигров больше)

    // Результаты
    vector<double> t_euler, t_rk4;
    vector<vector<double>> u_euler, u_rk4;

    cout << "Случай 1: Начальные условия x0 > y0" << endl;
    cout << "x0 = " << u0_case1[0] << " (олени), y0 = " << u0_case1[1] << " (тигры)" << endl;

    // Метод Эйлера
    eulerMethod(params_tiger_deer, t0, t_end, h, u0_case1, t_euler, u_euler);
    writeToFile("euler_case1.csv", t_euler, u_euler, "Euler");

    double euler_error_x1, euler_error_y1;
    calculateError(u_euler, x_eq, y_eq, euler_error_x1, euler_error_y1);

    // Метод Рунге-Кутты 4
    rungeKutta4(params_tiger_deer, t0, t_end, h, u0_case1, t_rk4, u_rk4);
    writeToFile("rk4_case1.csv", t_rk4, u_rk4, "RK4");

    double rk4_error_x1, rk4_error_y1;
    calculateError(u_rk4, x_eq, y_eq, rk4_error_x1, rk4_error_y1);

    cout << "Средняя ошибка метода Эйлера: x_err = " << euler_error_x1
        << ", y_err = " << euler_error_y1 << endl;
    cout << "Средняя ошибка метода РК4:    x_err = " << rk4_error_x1
        << ", y_err = " << rk4_error_y1 << endl;
    cout << endl;

    cout << "Случай 2: Начальные условия x0 < y0" << endl;
    cout << "x0 = " << u0_case2[0] << " (олени), y0 = " << u0_case2[1] << " (тигры)" << endl;

    // Метод Эйлера
    eulerMethod(params_tiger_deer, t0, t_end, h, u0_case2, t_euler, u_euler);
    writeToFile("euler_case2.csv", t_euler, u_euler, "Euler");

    double euler_error_x2, euler_error_y2;
    calculateError(u_euler, x_eq, y_eq, euler_error_x2, euler_error_y2);

    // Метод Рунге-Кутты 4
    rungeKutta4(params_tiger_deer, t0, t_end, h, u0_case2, t_rk4, u_rk4);
    writeToFile("rk4_case2.csv", t_rk4, u_rk4, "RK4");

    double rk4_error_x2, rk4_error_y2;
    calculateError(u_rk4, x_eq, y_eq, rk4_error_x2, rk4_error_y2);

    cout << "\nСредняя ошибка метода Эйлера: x_err = " << euler_error_x2
        << ", y_err = " << euler_error_y2 << endl;
    cout << "Средняя ошибка метода РК4:    x_err = " << rk4_error_x2
        << ", y_err = " << rk4_error_y2 << endl;
    cout << endl;

    // Сравнение методов
    cout << "Сравнение методов:" << endl;
    cout << "Отношение ошибок (Эйлер/РК4) для случая 1:" << endl;
    cout << "По x: " << euler_error_x1 / rk4_error_x1 << endl;
    cout << "По y: " << euler_error_y1 / rk4_error_y1 << endl;

    cout << "\nОтношение ошибок (Эйлер/РК4) для случая 2:" << endl;
    cout << "По x: " << euler_error_x2 / rk4_error_x2 << endl;
    cout << "По y: " << euler_error_y2 / rk4_error_y2 << endl;

    return 0;
}

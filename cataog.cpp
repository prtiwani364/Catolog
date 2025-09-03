#include <bits/stdc++.h>
#include <nlohmann/json.hpp>
#include <Eigen/Dense>

using json = nlohmann::json;
using namespace std;
using namespace Eigen;

// Convert string in given base to decimal (long long)
long long base_to_decimal(const string& value_str, const string& base_str) {
    int base = stoi(base_str);
    long long result = 0;
    for (char c : value_str) {
        int digit;
        if (isdigit(c)) digit = c - '0';
        else if (isalpha(c)) digit = tolower(c) - 'a' + 10;
        else throw invalid_argument("Invalid digit in base conversion");
        if (digit >= base) throw invalid_argument("Digit exceeds base");
        result = result * base + digit;
    }
    return result;
}

// Solve polynomial coefficients
VectorXd solve_polynomial(const string& json_input) {
    json data = json::parse(json_input);

    int n = data["keys"]["n"];
    int k = data["keys"]["k"];
    int degree = k - 1;

    vector<double> roots;
    vector<double> values;

    // Collect first k roots
    vector<int> numericKeys;
    for (auto& el : data.items()) {
        if (el.key() != "keys") {
            numericKeys.push_back(stoi(el.key()));
        }
    }
    sort(numericKeys.begin(), numericKeys.end());

    int count = 0;
    for (int key : numericKeys) {
        count++;
        double x = sqrt((double)key);
        long long y = base_to_decimal(data[to_string(key)]["value"], data[to_string(key)]["base"]);
        roots.push_back(x);
        values.push_back((double)y);
        if (count == k) break;
    }

    // Build Vandermonde matrix
    MatrixXd V(k, degree + 1);
    for (int i = 0; i < k; i++) {
        V(i, 0) = 1.0;
        for (int j = 1; j <= degree; j++) {
            V(i, j) = V(i, j - 1) * roots[i];
        }
    }

    VectorXd Y(k);
    for (int i = 0; i < k; i++) Y(i) = values[i];

    // Solve system
    VectorXd C = V.colPivHouseholderQr().solve(Y);
    return C;
}

int main() {
    string json_input_2 = R"(
{
"keys": {
    "n": 10,
    "k": 7
  },
  "1": {
    "base": "6",
    "value": "13444211440455345511"
  },
  "2": {
    "base": "15",
    "value": "aed7015a346d635"
  },
  "3": {
    "base": "15",
    "value": "6aeeb69631c227c"
  },
  "4": {
    "base": "16",
    "value": "e1b5e05623d881f"
  },
  "5": {
    "base": "8",
    "value": "316034514573652620673"
  },
  "6": {
    "base": "3",
    "value": "2122212201122002221120200210011020220200"
  },
  "7": {
    "base": "3",
    "value": "20120221122211000100210021102001201112121"
  },
  "8": {
    "base": "6",
    "value": "20220554335330240002224253"
  },
  "9": {
    "base": "12",
    "value": "45153788322a1255483"
  },
  "10": {
    "base": "7",
    "value": "1101613130313526312514143"
  }
}
)";

    VectorXd coefficients = solve_polynomial(json_input_2);
    cout << "Polynomial coefficients for test case 2:\n";
    for (int i = 0; i < coefficients.size(); i++) {
        cout << "c_" << i << " = " << coefficients[i] << "\n";
    }
}

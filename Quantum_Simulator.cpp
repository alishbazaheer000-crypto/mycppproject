#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdlib>
#include <ctime>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace std;
typedef complex<double> Complex;

const double EPS = 1e-10;
const double INV_SQRT2 = 1.0 / sqrt(2.0);
const int MAX_QUBITS = 10;

string toText(int x) {
    ostringstream out;
    out << x;
    return out.str();
}

struct SparseEntry {
    int r, c;
    Complex v;
};

// COO sparse matrix: only non-zero entries are stored
class SparseMatrix {
    int rows, cols;
    vector<SparseEntry> entries;
public:
    SparseMatrix(int r, int c) : rows(r), cols(c) {
        if (r <= 0 || c <= 0) throw invalid_argument("Invalid sparse dimensions.");
    }
    void addEntry(int r, int c, Complex v) {
        if (r < 0 || r >= rows || c < 0 || c >= cols) throw out_of_range("Index out of range.");
        for (size_t i = 0; i < entries.size(); ++i) {
            if (entries[i].r == r && entries[i].c == c) {
                entries[i].v += v;
                if (abs(entries[i].v) <= EPS) entries.erase(entries.begin() + i);
                return;
            }
        }
        if (abs(v) > EPS) {
            SparseEntry e;
            e.r = r;
            e.c = c;
            e.v = v;
            entries.push_back(e);
        }
    }
    int getRows() const { return rows; }
    int getColumns() const { return cols; }
    size_t memoryBytes() const { return entries.size() * sizeof(SparseEntry); }
    const vector<SparseEntry>& getEntries() const { return entries; }
};

SparseMatrix makeSparseGate(char gate) {
    SparseMatrix m(2, 2);
    if (gate == 'X') {
        m.addEntry(0, 1, Complex(1, 0));
        m.addEntry(1, 0, Complex(1, 0));
    } else {
        m.addEntry(0, 0, Complex(1, 0));
        m.addEntry(1, 1, Complex(-1, 0));
    }
    return m;
}

class QuantumState {
    int n;
    vector<Complex> amp;

    void applyPair(const Complex m[4], int target) {
        size_t step = size_t(1) << target;
        for (size_t base = 0; base < amp.size(); base += 2 * step) {
            for (size_t off = 0; off < step; ++off) {
                size_t i0 = base + off, i1 = i0 + step;
                Complex a = amp[i0], b = amp[i1];
                amp[i0] = m[0] * a + m[1] * b;
                amp[i1] = m[2] * a + m[3] * b;
            }
        }
    }
public:
    explicit QuantumState(int qubits) : n(qubits) {
        if (n < 1 || n > MAX_QUBITS) throw invalid_argument("Qubits must be 1..10.");
        amp.resize(size_t(1) << n);
        reset();
    }
    int getQubitCount() const { return n; }
    bool valid(int q) const { return q >= 0 && q < n; }
    size_t memoryBytes() const { return amp.size() * sizeof(Complex); }
    void reset() {
        fill(amp.begin(), amp.end(), Complex(0, 0));
        amp[0] = Complex(1, 0);
    }
    void applyGate(char g, int target) {
        if (!valid(target)) throw out_of_range("Invalid target qubit.");
        Complex m[4];
        if (g == 'X') {
            m[1] = 1.0;
            m[2] = 1.0;
        } else if (g == 'Z') {
            m[0] = 1.0;
            m[3] = -1.0;
        } else {
            m[0] = INV_SQRT2;
            m[1] = INV_SQRT2;
            m[2] = INV_SQRT2;
            m[3] = -INV_SQRT2;
        }
        applyPair(m, target);
    }
    void applyCNOT(int c, int t) {
        if (!valid(c) || !valid(t) || c == t) throw out_of_range("Invalid CNOT qubits.");
        size_t cm = size_t(1) << c, tm = size_t(1) << t;
        for (size_t i = 0; i < amp.size(); ++i)
            if ((i & cm) && !(i & tm)) swap(amp[i], amp[i | tm]);
    }
    void applySparse(const SparseMatrix& g, int target) {
        if (!valid(target) || g.getRows() != 2 || g.getColumns() != 2)
            throw invalid_argument("Need valid qubit and 2x2 sparse gate.");
        Complex d[4];
        const vector<SparseEntry>& list = g.getEntries();
        for (size_t i = 0; i < list.size(); ++i)
            d[list[i].r * 2 + list[i].c] += list[i].v;
        applyPair(d, target);
    }
    double totalProb() const {
        double s = 0.0;
        for (size_t i = 0; i < amp.size(); ++i) s += norm(amp[i]);
        return s;
    }
    size_t sample() const {
        double r = rand() / (RAND_MAX + 1.0), c = 0.0;
        size_t last = 0;
        for (size_t i = 0; i < amp.size(); ++i) {
            double p = norm(amp[i]);
            if (p <= EPS) continue;
            last = i;
            c += p;
            if (r < c) return i;
        }
        return last;
    }
    string bits(size_t i) const {
        string s(n, '0');
        for (int b = 0; b < n; ++b)
            if (i & (size_t(1) << (n - 1 - b))) s[b] = '1';
        return s;
    }
    void display() const {
        cout << fixed << setprecision(5);
        for (size_t i = 0; i < amp.size(); ++i)
            cout << "|" << bits(i) << "> (" << i << ")  amp=" << amp[i]
                 << "  P=" << norm(amp[i]) << '\n';
        cout << "Total probability = " << totalProb() << '\n';
    }
};

void showTensorMeta(int q) {
    const char* names[3] = { "Initial state", "Gate operator", "Output state" };
    int sizes[3] = { q, 2 * q, q };
    cout << "Tensor-network metadata (no contraction):\n";
    for (int i = 0; i < 3; ++i) {
        cout << "  Node " << i + 1 << " (" << names[i] << "): [";
        for (int j = 0; j < sizes[i]; ++j)
            cout << 2 << (j + 1 < sizes[i] ? ", " : "");
        cout << "]\n";
    }
}

int readInt(const string& prompt) {
    int x;
    while (true) {
        cout << prompt;
        if (cin >> x) return x;
        if (cin.eof()) exit(0);
        cout << "Enter a valid integer.\n";
        cin.clear();
        cin.ignore(numeric_limits<streamsize>::max(), '\n');
    }
}

int readQubit(const QuantumState& s, const string& role) {
    while (true) {
        int q = readInt(role + " qubit (0.." + toText(s.getQubitCount() - 1) + "): ");
        if (s.valid(q)) return q;
        cout << "Out of range.\n";
    }
}

// average time in ns over many runs (one run is too fast to measure)
double timeGate(const QuantumState& state, const SparseMatrix* sp) {
    const int RUNS = 20000;
    QuantumState copy = state;
    clock_t start = clock();
    for (int i = 0; i < RUNS; ++i) {
        if (sp) copy.applySparse(*sp, 0);
        else copy.applyGate('X', 0);
    }
    return double(clock() - start) / CLOCKS_PER_SEC * 1e9 / RUNS;
}

int main() {
    srand(static_cast<unsigned>(time(0)));

    int q = readInt("Qubits (1-10): ");
    while (q < 1 || q > MAX_QUBITS) q = readInt("Qubits (1-10): ");

    QuantumState state(q);
    vector<string> history;

    while (true) {
        cout << "\n1:X  2:Z  3:H  4:CNOT  5:SparseX  6:SparseZ  7:State  8:History\n"
             << "9:Tensor  10:Compare  11:Norm  12:Sample  13:Reset  0:Exit\n";
        int ch = readInt("Choice: ");
        if (ch == 0) break;

        if (ch >= 1 && ch <= 3) {
            char g = (ch == 1 ? 'X' : (ch == 2 ? 'Z' : 'H'));
            int t = readQubit(state, "Target");
            state.applyGate(g, t);
            history.push_back(string(1, g) + "(t=" + toText(t) + ")");
            cout << "Gate applied.\n";
        } else if (ch == 4) {
            if (q < 2) {
                cout << "CNOT needs at least 2 qubits.\n";
                continue;
            }
            int c = readQubit(state, "Control");
            int t = readQubit(state, "Target");
            while (t == c) {
                cout << "Must differ.\n";
                t = readQubit(state, "Target");
            }
            state.applyCNOT(c, t);
            history.push_back("CNOT(c=" + toText(c) + ",t=" + toText(t) + ")");
            cout << "Gate applied.\n";
        } else if (ch == 5 || ch == 6) {
            char g = (ch == 5 ? 'X' : 'Z');
            int t = readQubit(state, "Target");
            state.applySparse(makeSparseGate(g), t);
            history.push_back(string("Sparse") + g + "(t=" + toText(t) + ")");
            cout << "Gate applied.\n";
        } else if (ch == 7) {
            state.display();
        } else if (ch == 8) {
            if (history.empty()) cout << "No gates yet.\n";
            for (size_t i = 0; i < history.size(); ++i)
                cout << i + 1 << ". " << history[i] << '\n';
        } else if (ch == 9) {
            showTensorMeta(q);
        } else if (ch == 10) {
            SparseMatrix sp = makeSparseGate('X');
            double sv = timeGate(state, 0);
            double sm = timeGate(state, &sp);
            cout << fixed << setprecision(1)
                 << "Statevector: " << state.memoryBytes() << " B (" << sv << " ns) | "
                 << "Sparse gate: " << sp.memoryBytes() << " B (" << sm << " ns)\n";
        } else if (ch == 11) {
            double p = state.totalProb();
            cout << fixed << setprecision(10) << "Sum=" << p
                 << (fabs(p - 1.0) < 1e-8 ? " [PASS]\n" : " [FAIL]\n");
        } else if (ch == 12) {
            cout << "Measured: |" << state.bits(state.sample()) << ">\n";
        } else if (ch == 13) {
            state.reset();
            history.clear();
            cout << "Reset.\n";
        } else {
            cout << "Invalid choice.\n";
        }
    }
    cout << "Exit norm: " << fixed << setprecision(6) << state.totalProb() << '\n';
    cout << "Press Enter to close...";
    cin.ignore(numeric_limits<streamsize>::max(), '\n');
    cin.get();
    return 0;
}

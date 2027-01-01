# QUANTUM CIRCUIT SIMULATOR
WITH TENSOR NETWORKS AND SPARSE MATRICES
Introduction
Quantum computing is a modern area of computer science that uses quantum bits, called qubits, to process information. A classical bit has a value of either 0 or 1, while a qubit is represented by a combination of complex probability amplitudes for the states |0⟩ and |1⟩. Quantum circuits perform computations by applying operations known as quantum gates.
The Quantum Circuit Simulator is an educational software project implemented in C++17. It allows a user to choose a small number of qubits (1 to 10), apply basic gates, and observe the resulting quantum state and measurement probabilities on an ordinary classical computer.
Problem Statement
As the number of qubits increases, the amount of information required by a direct statevector simulation grows exponentially as O(2^n). Dense matrix representations require even more storage. This project develops a compact C++17 simulator that uses statevectors as a reference while demonstrating COO sparse-matrix storage and tensor-network metadata.
Core Concepts & Tracking
•	Data Structures and Algorithms: dynamic vectors, complex numbers, COO sparse matrices, and tensor-network metadata.
•	Quantum Gates: Pauli-X, Pauli-Z, Hadamard (H), Controlled-NOT (CNOT), and sparse X/Z gates.
•	Circuit History: ordered list of applied gates and their target/control qubits.
•	Analysis: normalization check, measurement sampling, and statevector vs sparse memory/runtime comparison.
Scope of the Project
The project is a classical educational prototype for simulating small quantum circuits (up to 10 qubits). It does not connect to or control real quantum hardware.
Project Novelty
 
Figure: Quantum circuit, qubit state, Bloch sphere and tensor-network concepts.
 
CHAPTER 02
OBJECTIVES, TOOLS AND WORKING
Objectives
•	Develop a clean, compact educational quantum circuit simulator in C++17.
•	Represent quantum states using complex<double> amplitudes.
•	Implement Pauli-X, Pauli-Z, Hadamard, and CNOT gate operations.
•	Implement a COO-format SparseMatrix class with automatic duplicate-entry merging.
•	Provide circuit history tracking, normalization verification, and measurement sampling.
•	Compare statevector and sparse-matrix memory usage and execution time.
Tools and Technologies
•	Programming Language: C++17
•	IDE / Compiler: Visual Studio Code / Dev-C++ / Code::Blocks (g++)
•	Core Libraries: C++ Standard Library (<vector>, <complex>, <chrono>, <random>, <cmath>)
•	Interface: Console-based, menu-driven prototype (Options 0–13)
Main Classes / Functions Used
Class / Function	Purpose
SparseEntry	Stores one non-zero matrix entry using row (r), column (c), and complex value (v).
SparseMatrix	Maintains COO non-zero entries, merges duplicates, and computes memory bytes.
makeSparseGate()	Constructs 2x2 sparse Pauli-X or Pauli-Z gate matrices.
QuantumState	Stores 2^n complex amplitudes, applies X/Z/H/CNOT and sparse gates, checks normalization, and samples outcomes.
TensorNode	Metadata struct holding a tensor node name and dimension vector.
showTensorMeta()	Displays dynamic tensor-network metadata for the selected qubit count.

 
CHAPTER 03
ANALYSIS AND REQUIREMENTS SPECIFICATION
3.1 Functional Requirements
•	User can select 1 to 10 qubits initialized to |00...0⟩.
•	User can apply Pauli-X, Pauli-Z, Hadamard, CNOT, Sparse-X, and Sparse-Z gates.
•	User can display the full statevector with binary kets, amplitudes, and probabilities.
•	User can view applied gate history, sample measurements, reset state, and run comparisons.
3.2 Non-Functional Requirements
Requirement	Description
Correctness	Gate operations match analytical results for tested small circuits.
Reliability	Input validation and exception handling prevent invalid indices or crashes.
Usability	Simple single-line console menu (0–13).
Performance	Uses size_t bitmasks and O(nnz) sparse storage; measures live ns runtime.
Portability	Pure standard C++17 with no external libraries required.

3.3 Hardware & Software Specifications
•	Hardware: Intel Core i3/i5 or equivalent AMD processor; 4 GB RAM minimum (8 GB recommended).
•	Software: Windows 10/11 or Linux, g++ with C++17 support, Microsoft Word.
 
CHAPTER 04
DESIGN OF THE PROJECT
Algorithm
1. Start the system and prompt for number of qubits q (1 to 10).
2. Validate q and initialize statevector to |00...0⟩.
3. Display the menu (X, Z, H, CNOT, SparseX, SparseZ, State, History, Tensor, Compare, Norm, Sample, Reset, Exit).
4. Read choice and validate target/control qubit indices.
5. Apply the selected gate and record it in circuit history.
6. When requested, display probabilities, verify normalization (sum ≈ 1), sample measurement, or compare memory/runtime.
7. Repeat until Exit (0), print final normalization, and stop.
Data Structure Complexity
Structure / Method	Used For	Complexity
Statevector (amp)	Stores 2^n complex amplitudes	Space: O(2^n)
Single-qubit gate	Pairwise amplitude update	Time: O(2^n)
SparseMatrix (COO)	Stores non-zero entries only	Space: O(nnz)
TensorNetwork metadata	Stores node names and dimensions	Space: O(n)

Flowchart
 IMPLEMENTATION
Compile and Run Command
g++ -std=c++17 -O2 -Wall -Wextra sim_short.cpp -o sim_short
./sim_short

5.1 Complete Compact C++17 Source Code
#include <algorithm>
#include <chrono>
#include <cmath>
#include <complex>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

using namespace std;
using Complex = complex<double>;
using clk = chrono::high_resolution_clock;

constexpr double EPS = 1e-10;
const double INV_SQRT2 = 1.0 / sqrt(2.0);
constexpr int MAX_QUBITS = 10;

struct SparseEntry { int r, c; Complex v; };

class SparseMatrix {
    int rows, cols;
    vector<SparseEntry> entries;
public:
    SparseMatrix(int r, int c) : rows(r), cols(c) {
        if (r <= 0 || c <= 0) throw invalid_argument("Invalid sparse dimensions.");
    }
    void addEntry(int r, int c, Complex v) {
        if (r < 0 || r >= rows || c < 0 || c >= cols) throw out_of_range("Index out of range.");
        for (auto it = entries.begin(); it != entries.end(); ++it) {
            if (it->r == r && it->c == c) {
                it->v += v;
                if (abs(it->v) <= EPS) entries.erase(it);
                return;
            }
        }
        if (abs(v) > EPS) entries.push_back({r, c, v});
    }
    int getRows() const { return rows; }
    int getColumns() const { return cols; }
    size_t nonZeroCount() const { return entries.size(); }
    size_t memoryBytes() const { return entries.size() * sizeof(SparseEntry); }
    const vector<SparseEntry>& getEntries() const { return entries; }
};

SparseMatrix makeSparseGate(char gate) {
    SparseMatrix m(2, 2);
    if (gate == 'X') { m.addEntry(0, 1, 1.0); m.addEntry(1, 0, 1.0); }
    else             { m.addEntry(0, 0, 1.0); m.addEntry(1, 1, -1.0); }
    return m;
}

class QuantumState {
    int n;
    vector<Complex> amp;

    void applyPair(const Complex m[4], int target) {
        size_t step = size_t{1} << target;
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
    explicit QuantumState(int qubits) : n(qubits), amp(size_t{1} << qubits, 0.0) {
        if (n < 1 || n > MAX_QUBITS) throw invalid_argument("Qubits must be 1..10.");
        reset();
    }
    int getQubitCount() const { return n; }
    bool valid(int q) const { return q >= 0 && q < n; }
    size_t memoryBytes() const { return amp.size() * sizeof(Complex); }
    void reset() { fill(amp.begin(), amp.end(), 0.0); amp[0] = 1.0; }

    void applyGate(char g, int target) {
        if (!valid(target)) throw out_of_range("Invalid target qubit.");
        if (g == 'X')      { Complex m[4] = {0, 1, 1, 0}; applyPair(m, target); }
        else if (g == 'Z') { Complex m[4] = {1, 0, 0, -1}; applyPair(m, target); }
        else if (g == 'H') { Complex m[4] = {INV_SQRT2, INV_SQRT2, INV_SQRT2, -INV_SQRT2}; applyPair(m, target); }
    }
    void applyCNOT(int c, int t) {
        if (!valid(c) || !valid(t) || c == t) throw out_of_range("Invalid CNOT qubits.");
        size_t cm = size_t{1} << c, tm = size_t{1} << t;
        for (size_t i = 0; i < amp.size(); ++i)
            if ((i & cm) && !(i & tm)) swap(amp[i], amp[i | tm]);
    }
    void applySparse(const SparseMatrix& g, int target) {
        if (!valid(target) || g.getRows() != 2 || g.getColumns() != 2)
            throw invalid_argument("Need valid qubit and 2x2 sparse gate.");
        Complex d[4] = {0, 0, 0, 0};
        for (const auto& e : g.getEntries()) d[e.r * 2 + e.c] += e.v;
        applyPair(d, target);
    }
    double totalProb() const {
        double s = 0.0;
        for (auto& v : amp) s += norm(v);
        return s;
    }
    size_t sample(mt19937_64& rng) const {
        double r = uniform_real_distribution<double>(0.0, 1.0)(rng), c = 0.0;
        for (size_t i = 0; i < amp.size(); ++i) { c += norm(amp[i]); if (r <= c) return i; }
        return amp.size() - 1;
    }
    void display() const {
        cout << fixed << setprecision(5);
        for (size_t i = 0; i < amp.size(); ++i) {
            string bits(n, '0');
            for (int b = 0; b < n; ++b) if (i & (size_t{1} << (n - 1 - b))) bits[b] = '1';
            cout << "|" << bits << "> (" << i << ")  amp=" << amp[i] << "  P=" << norm(amp[i]) << '\n';
        }
        cout << "Total probability = " << totalProb() << '\n';
    }
};

struct TensorNode { string name; vector<int> dims; };

void showTensorMeta(int q) {
    vector<TensorNode> nodes = {
        {"Initial state", vector<int>(q, 2)},
        {"Gate operator", vector<int>(2 * q, 2)},
        {"Output state",  vector<int>(q, 2)}
    };
    cout << "Tensor-network metadata (no contraction):\n";
    for (size_t i = 0; i < nodes.size(); ++i) {
        cout << "  Node " << i + 1 << " (" << nodes[i].name << "): [";
        for (size_t j = 0; j < nodes[i].dims.size(); ++j)
            cout << nodes[i].dims[j] << (j + 1 < nodes[i].dims.size() ? ", " : "");
        cout << "]\n";
    }
}

int readInt(const string& prompt) {
    int x;
    while (true) {
        cout << prompt;
        if (cin >> x) return x;
        cout << "Enter a valid integer.\n";
        cin.clear();
        cin.ignore(numeric_limits<streamsize>::max(), '\n');
    }
}

int readQubit(const QuantumState& s, const string& role) {
    while (true) {
        int q = readInt(role + " qubit (0.." + to_string(s.getQubitCount() - 1) + "): ");
        if (s.valid(q)) return q;
        cout << "Out of range.\n";
    }
}

int main() {
    int q = readInt("Qubits (1-10): ");
    QuantumState state(q);
    vector<string> history;
    mt19937_64 rng(random_device{}());

    while (true) {
        cout << "\n1:X  2:Z  3:H  4:CNOT  5:SparseX  6:SparseZ  7:State  8:History\n"
             << "9:Tensor  10:Compare  11:Norm  12:Sample  13:Reset  0:Exit\n";
        int ch = readInt("Choice: ");
        try {
            if (ch == 0) break;
            if (ch >= 1 && ch <= 3) {
                char g = (ch == 1 ? 'X' : (ch == 2 ? 'Z' : 'H'));
                int t = readQubit(state, "Target");
                state.applyGate(g, t);
                history.push_back(string(1, g) + "(t=" + to_string(t) + ")");
            } else if (ch == 4) {
                int c = readQubit(state, "Control"), t = readQubit(state, "Target");
                while (t == c) { cout << "Must differ.\n"; t = readQubit(state, "Target"); }
                state.applyCNOT(c, t);
                history.push_back("CNOT(c=" + to_string(c) + ",t=" + to_string(t) + ")");
            } else if (ch == 5 || ch == 6) {
                char g = (ch == 5 ? 'X' : 'Z');
                int t = readQubit(state, "Target");
                auto sp = makeSparseGate(g);
                state.applySparse(sp, t);
                history.push_back(string("Sparse") + g + "(t=" + to_string(t) + ")");
            } else if (ch == 7) state.display();
            else if (ch == 8) {
                if (history.empty()) cout << "No gates yet.\n";
                else for (size_t i = 0; i < history.size(); ++i) cout << i + 1 << ". " << history[i] << '\n';
            } else if (ch == 9) showTensorMeta(q);
            else if (ch == 10) {
                auto sp = makeSparseGate('X');
                auto t0 = clk::now(); QuantumState a = state; a.applyGate('X', 0); auto t1 = clk::now();
                auto t2 = clk::now(); QuantumState b = state; b.applySparse(sp, 0); auto t3 = clk::now();
                cout << "SV: " << state.memoryBytes() << "B (" << (t1 - t0).count() << "ns) | "
                     << "Sparse: " << sp.memoryBytes() << "B (" << (t3 - t2).count() << "ns)\n";
            } else if (ch == 11) {
                double p = state.totalProb();
                cout << setprecision(10) << "Sum=" << p << (abs(p - 1.0) < 1e-8 ? " [PASS]\n" : " [FAIL]\n");
            } else if (ch == 12) cout << "Measured: |" << state.sample(rng) << ">\n";
            else if (ch == 13) { state.reset(); history.clear(); cout << "Reset.\n"; }
            else cout << "Invalid choice.\n";
        } catch (const exception& e) {
            cout << "Error: " << e.what() << '\n';
        }
    }
    cout << "Exit norm: " << setprecision(6) << state.totalProb() << '\n';
    return 0;
}

5.2 Comparison of Simulation Methods
 
Figure: Conceptual comparison of statevector, sparse-matrix and tensor-network representations.
5.3 Sample Console Output (1-Qubit Hadamard Test)
Qubits (1-10): 1

1:X  2:Z  3:H  4:CNOT  5:SparseX  6:SparseZ  7:State  8:History
9:Tensor  10:Compare  11:Norm  12:Sample  13:Reset  0:Exit
Choice: 3
Target qubit (0..0): 0

Choice: 7
|0> (0)  amp=(0.70711,0.00000)  P=0.50000
|1> (1)  amp=(0.70711,0.00000)  P=0.50000
Total probability = 1.00000

5.4 Test Cases
ID	Operation	Expected Result
TC-01	1 qubit, no gate	State remains |0⟩; P = 1.00000.
TC-02	Pauli-X on |0⟩	State becomes |1⟩; P = 1.00000.
TC-03	Pauli-Z on |0⟩	Measurement remains |0⟩.
TC-04	Hadamard on |0⟩	Both |0⟩ and |1⟩ have P = 0.50000.
TC-05	CNOT with control=0	Target qubit is not flipped.
TC-06	Invalid qubit index	Program prints 'Out of range.' and re-prompts.

 
CHAPTER 06
CONCLUSION AND FUTURE WORK
Conclusion
The Quantum Circuit Simulator is an educational C++17 project demonstrating basic quantum circuit operations and three data representations: statevectors, COO sparse matrices (with duplicate merging), and tensor-network metadata.
Future Work
•	Implement full tensor-network contraction for selected circuit structures.
•	Add parameterized rotation gates (RX, RY, RZ, S, T).
•	Develop a graphical user interface (GUI) for visual circuit building.
•	Add simple quantum noise models and larger circuit benchmarks.
References
•	C++ Reference: https://en.cppreference.com/w/
•	Eigen Library Documentation: https://eigen.tuxfamily.org/dox/
•	Nielsen, M. A. & Chuang, I. L., Quantum Computation and Quantum Information, Cambridge University 

Figure: General flow of the Quantum Circuit Simulator.


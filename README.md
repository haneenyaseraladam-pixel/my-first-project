# my-first-project part 
import numpy as np
import sympy as sp
def read_matrix(prompt="Enter matrix"):
    print(f"{prompt}:")
    r = int(input(" number of rows = "))
    c = int(input(" number of columns = "))
    print("Enter rows one by one, numbers separated by spaces.")
    mat = []
    for i in range(r):
        row = input(f" row {i+1}: ").strip().split()
        if len(row) != c:
            raise ValueError("Number of entries in row does not match columns.")
        mat.append([sp.Rational(x) for x in row])  # use Rational for exact arithmetic
    return sp.Matrix(mat)

def read_vector(prompt="Enter vector"):
    print(f"{prompt}:")
    n = int(input(" length = "))
    vals = input(" Enter values separated by spaces: ").strip().split()
    if len(vals) != n:
        raise ValueError("Number of entries does not match length.")
    return sp.Matrix([sp.Rational(x) for x in vals])
def compute_REF(mat):
    M = mat.copy()
    M_echelon = M.echelon_form()
    return M_echelon

def compute_RREF(mat):
    M = mat.copy()
    rref_mat, pivots = M.rref()
    return rref_mat, pivots
def mat_add(A, B):
    return A + B

def mat_sub(A, B):
    return A - B

def mat_scalar_mul(A, k):
    return k * A

def mat_mul(A, B):
    return A * B
def determinant(A):
    if A.rows != A.cols:
        raise ValueError("Determinant defined only for square matrices.")
    return sp.simplify(A.det())

def cramer(A, b):
    if A.rows != A.cols or b.rows != A.rows:
        raise ValueError("Dimensions mismatch for Cramer's rule.")
    detA = A.det()
    if detA == 0:
        raise ValueError("System singular: Cramer's rule not applicable (determinant = 0).")
    n = A.rows
    sol = []
    for i in range(n):
        Ai = A.copy()
        Ai[:, i] = b
        sol.append(sp.simplify(Ai.det() / detA))
    return sp.Matrix(sol)
def linear_independence(vectors):

    M = sp.Matrix.hstack(*vectors)
    rank = M.rank()
    independent = rank == len(vectors)
    return independent, rank

def basis_and_dimension(vectors):

    M = sp.Matrix.hstack(*vectors)
    rref_mat, pivots = M.rref()
    basis = [M.col(i) for i in pivots]
    dim = len(basis)
    return basis, dim

def row_and_column_space_bases(A):
    row_basis = A.rowspace()
    col_basis = A.columnspace()
    return row_basis, col_basis
def eigen_info(A):
    if A.rows != A.cols:
        raise ValueError("Eigenvalues defined only for square matrices.")
    ev = A.eigenvals()
    evecs = A.eigenvects()
    return ev, evecs

def try_diagonalize(A):
    if A.rows != A.cols:
        raise ValueError("Diagonalization only for square matrices.")
    P = A.diagonalize()[0]
    D = A.diagonalize()[1]
    return P, D

def print_menu():
    print("\n===== Linear Algebra Tool Menu =====")
    print("1  - Row Echelon Form (REF)")
    print("2  - Reduced Row Echelon Form (RREF)")
    print("3  - Matrix algebra (add, sub, scalar multiply, multiply)")
    print("4  - Determinant")
    print("5  - Cramer's Rule (solve Ax=b)")
    print("6  - Linear independence check for vectors")
    print("7  - Basis and dimension, row/column space bases")
    print("8  - Eigenvalues and eigenvectors")
    print("9  - Diagonalization (if possible)")
    print("0  - Exit")

def main():
    while True:
        print_menu()
        choice = input("Choose an option: ").strip()
        try:
            if choice == "1":
                A = read_matrix("Matrix for REF")
                print("Row Echelon Form (REF):")
                print(compute_REF(A))
            elif choice == "2":
                A = read_matrix("Matrix for RREF")
                rref_mat, pivots = compute_RREF(A)
                print("RREF:")
                print(rref_mat)
                print("Pivots at columns:", pivots)
            elif choice == "3":
                print("Matrix algebra: choose operation")
                op = input("op (add/sub/scalar/mul): ").strip()
                if op in ("add","sub","mul"):
                    A = read_matrix("Matrix A")
                    B = read_matrix("Matrix B")
                    if op=="add":
                        print(mat_add(A,B))
                    elif op=="sub":
                        print(mat_sub(A,B))
                    elif op=="mul":
                        print(mat_mul(A,B))
                elif op=="scalar":
                    A = read_matrix("Matrix A")
                    k = sp.Rational(input("Enter scalar k: ").strip())
                    print(mat_scalar_mul(A, k))
                else:
                    print("Unknown operation.")
            elif choice == "4":
                A = read_matrix("Matrix for Determinant")
                print("Determinant = ", determinant(A))
            elif choice == "5":
                A = read_matrix("Matrix A (square)")
                b = read_vector("Right-hand side vector b")
                sol = cramer(A, b)
                print("Solution x:")
                print(sol)
            elif choice == "6":
                print("Enter vectors (will be columns). How many vectors?")
                m = int(input("Number of vectors = "))
                vecs = []
                for i in range(m):
                    vecs.append(read_vector(f"Vector {i+1}"))
                indep, rank = linear_independence(vecs)
                print("Independent?" , indep, " Rank =", rank)
            elif choice == "7":
                print("Enter vectors to span (as columns):")
                m = int(input("Number of vectors = "))
                vecs = []
                for i in range(m):
                    vecs.append(read_vector(f"Vector {i+1}"))
                basis, dim = basis_and_dimension(vecs)
                print("Basis for span (columns):")
                for b in basis:
                    print(b)
                print("Dimension =", dim)
                A = sp.Matrix.hstack(*vecs)
                r_basis, c_basis = row_and_column_space_bases(A)
                print("Row space basis:")
                for r in r_basis:
                    print(r)
                print("Column space basis:")
                for c in c_basis:
                    print(c)
            elif choice == "8":
                A = read_matrix("Matrix for eigen computation")
                ev_dict, ev_list = eigen_info(A)
                print("Eigenvalues and multiplicities:")
                print(ev_dict)
                print("Eigenvectors (value, multiplicity, eigenvectors):")
                for item in ev_list:
                    print(item)
            elif choice == "9":
                A = read_matrix("Matrix for diagonalization test")
                try:
                    P, D = try_diagonalize(A)
                    print("Matrix P (eigenvectors):")
                    print(P)
                    print("Diagonal matrix D:")
                    print(D)
                    print("Verify A == P*D*P.inv()? :", sp.simplify(A - P*D*P.inv()) == sp.zeros(A.rows))
                except Exception as e:
                    print("Diagonalization failed:", e)
            elif choice == "0":
                print("Goodbye!")
                break
            else:
                print("Invalid choice.")
        except Exception as e:
            print("Error:", e)

if __name__ == "__main__":
    main()
   // part2 :
    import sys
from sympy import symbols, Function, dsolve, Eq, Derivative, sympify, exp, sin, cos
from sympy import simplify
from sympy.core.sympify import SympifyError

def solve_first_order_linear(x, y):
    print("\nYou chose: first-order linear ODE of form y' + p(x)*y = q(x).")
    p_str = input("Enter p(x) (example: 2/x or sin(x)): ").strip()
    q_str = input("Enter q(x) (example: 3 or exp(2*x) or 0): ").strip()
    try:
        p = sympify(p_str)
        q = sympify(q_str)ا
    except SympifyError as e:
        print("Error parsing p(x) or q(x):", e)
        return
    y_fun = Function('y')
    ode = Eq(Derivative(y_fun(x), x) + p*y_fun(x), q)
    sol = dsolve(ode, y_fun(x))
    print("\nSolution:")
    print(simplify(sol))

def solve_first_order_separable(x, y):
    print("\nYou chose: separable ODE of form y' = f(x)*g(y).")
    f_str = input("Enter f(x) (example: x**2 or exp(x)): ").strip()
    g_str = input("Enter g(y) (example: y or 1/y): ").strip()
    try:
        f = sympify(f_str)
        g = sympify(g_str)
    except SympifyError as e:
        print("Error parsing f(x) or g(y):", e)
        return
    y_fun = Function('y')
    ode = Eq(Derivative(y_fun(x), x), f * g.subs(symbols('y'), y_fun(x)))
    sol = dsolve(ode, y_fun(x))
    print("\nSolution:")
    print(simplify(sol))

def solve_second_order_constant_coeff(x, y):
    print("\nYou chose: second-order linear ODE with constant coefficients: a*y'' + b*y' + c*y = r(x)")
    a_str = input("Enter a (nonzero) (example: 1): ").strip()
    b_str = input("Enter b (example: 0): ").strip()
    c_str = input("Enter c (example: 4): ").strip()
    print("For r(x) enter one of: 0   or   const (like 5)   or   exp(k*x)   or   sin(k*x)   or   cos(k*x)")
    r_str = input("Enter r(x): ").strip()
    try:
        a = sympify(a_str)
        b = sympify(b_str)
        c = sympify(c_str)
        r = sympify(r_str)
    except SympifyError as e:
        print("Error parsing coefficients or r(x):", e)
        return
    if a == 0:
        print("Coefficient a must be non-zero for second-order ODE.")
        return
    y_fun = Function('y')
    ode = Eq(a*Derivative(y_fun(x), (x,2)) + b*Derivative(y_fun(x), x) + c*y_fun(x), r)
    sol = dsolve(ode, y_fun(x))
    print("\nSolution:")
    print(simplify(sol))

def main():
    print("=== Differential Equations Solver (simple command-line) ===")
    print("Choose equation type:")
    print("1) First-order: linear y' + p(x) y = q(x)")
    print("2) First-order: separable y' = f(x)*g(y)")
    print("3) Second-order: a*y'' + b*y' + c*y = r(x)  (constant coeffs)")
    choice = input("Enter 1, 2 or 3: ").strip()
    x = symbols('x')
    y = Function('y')
    if choice == '1':
        solve_first_order_linear(x, y)
    elif choice == '2':
        solve_first_order_separable(x, y)
    elif choice == '3':
        solve_second_order_constant_coeff(x, y)
    else:
        print("Invalid choice. Exiting.")
        sys.exit(1)

if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
Unified zero-trust verifier for Erdos Problem #1045 (n=5 regular pentagon optimality & uniqueness).
Runs:
  1. SymPy exact symbolic verification of KKT stationarity grad L(x*) = 0 (Perm 1 & Perm 2).
  2. 30-digit exact verification of LOG_REG5 strict lower bound.
  3. Clean C++17 (-O3 -Wall -Wextra -Werror) build and execution of cert_n5_complete.cpp.
"""
import os
import subprocess
import sys
import sympy as sp

DIR = os.path.dirname(os.path.abspath(__file__))

def run(cmd):
    print(f">>> {' '.join(cmd)}")
    res = subprocess.run(cmd, cwd=DIR, check=True)
    return res.returncode

def main():
    # Gate 1: Exact symbolic KKT stationarity
    run([sys.executable, "verify_kkt_symbolic.py"])

    # Gate 2: High-precision check of log(Delta_reg(5))
    exact = sp.N(5 * sp.log(5) - 20 * sp.log(sp.cos(sp.pi / 10)), 30)
    cpp_bound = 9.050825360601966
    assert float(exact) > cpp_bound, f"LOG_REG5 bound not strict: {exact} vs {cpp_bound}"
    print(f"Gate 2 PASSED: exact 30-digit log(Delta_reg(5)) = {exact} > {cpp_bound}")

    # Gate 3: Compile & run outward-rounded C++17 interval certifier
    run(["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
         "cert_n5_complete.cpp", "-o", "cert_n5_complete"])
    run(["./cert_n5_complete"])
    print("\nALL ZERO-TRUST GATES PASSED FOR ERDOS #1045 (n=5)!")

if __name__ == "__main__":
    main()

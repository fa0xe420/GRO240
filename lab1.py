import numpy as np
import sympy as sp
import sympy.physics.mechanics as me
import matplotlib.pyplot as plt

def exercice_1():
    L_A , L_N, L_B, L_C = 1, 1, 2, 2
    qA = sp.rad(30)
    
    qB = sp.symbols('qB')
    qC = sp.symbols('qC')

    equation_x = sp.Eq((-L_A*sp.cos(qA) - L_B*sp.cos(qB) + L_C*sp.cos(qC)), 0)
    equation_y = sp.Eq((-L_A*sp.sin(qA) - L_B*sp.sin(qB) + L_C*sp.sin(qC)), -L_N)
    
    # 여기에 넣는 3번째는 진짜 아무거나 넣어도 됨 그냥 계산을 시작하는 곳임
    sol = sp.nsolve([equation_x, equation_y], [qB, qC], [0, 1])

    print(sol)

def exercice_2():
    L_A , L_N, L_B, L_C = 1, 1, 2, 2
    qA = sp.rad(30)

    qB = sp.symbols('qB')
    qC = sp.symbols('qC')
    
    N = me.ReferenceFrame('N')
    A = me.ReferenceFrame('A')
    B = me.ReferenceFrame('B')
    C = me.ReferenceFrame('C')
    
    A.orient_axis(N, N.z, qA)
    B.orient_axis(N, N.z, qB)
    C.orient_axis(N, N.z, qC)

    O = me.Point('O')
    P = me.Point('P')
    Q = me.Point('Q')
    R = me.Point('R')

    P.set_pos(O, L_A * A.x)
    Q.set_pos(P, L_B * B.x)
    R.set_pos(Q, L_C * -C.x)
    O.set_pos(R, L_N * -N.y)

    r_PwO = P.pos_from(O)
    r_QwP = Q.pos_from(P)
    r_RwQ = R.pos_from(Q)
    r_OwR = O.pos_from(R)

    B = r_PwO + r_QwP + r_RwQ + r_OwR

    equation_x = me.dot(N.x, B)
    equation_y = me.dot(N.y, B)

    eq_x = sp.Eq(equation_x, 0)
    eq_y = sp.Eq(equation_y, 0)

    sol = sp.nsolve([eq_x, eq_y], [qB, qC], [0, 1])
    print(sol)


def main():
    exercice_1()
    exercice_2()

if __name__ == "__main__":
    main()



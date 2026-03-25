import numpy as np
import sympy as sp
import sympy.physics.mechanics as me
import matplotlib.pyplot as plt

def main():
    L_A , L_N, L_B, L_C, m_A, m_B, m_C = 1, 1, 2, 2, 10, 20, 20
    g = 9.81    # gravité

    qA = sp.symbols('qA')
    qB = sp.symbols('qB')
    qC = sp.symbols('qC')

    f_rox = sp.symbols('f_rox')
    f_roy = sp.symbols('f_roy')
    f_rpx = sp.symbols('f_rpx')
    f_rpy = sp.symbols('f_rpy')
    f_rqx = sp.symbols('f_rqx')
    f_rqy = sp.symbols('f_rqy')
    f_rrx = sp.symbols('f_rrx')
    f_rry = sp.symbols('f_rry')

    f_ga = m_A * g
    f_gb = m_B * g
    f_gc = m_C * g

    N = me.ReferenceFrame('N')
    A = me.ReferenceFrame('A')
    B = me.ReferenceFrame('B')
    C = me.ReferenceFrame('C')
    
    A.orient_axis(N, N.z, qA)
    B.orient_axis(N, N.z, qB)
    C.orient_axis(N, N.z, qC)

    O = me.Point('O')

    Acm = me.Point('Acm')
    Bcm = me.Point('Bcm')
    Ccm = me.Point('Ccm')
    
    PA = me.Point('PA')
    PB = me.Point('PB')

    QB = me.Point('QB')
    QC = me.Point('QC')

    R = me.Point('R')

    O.set_pos(R, -L_N * N.y)

    # base A
    Acm.set_pos(O, (L_A/2) * A.x)
    PA.set_pos(O, L_A * A.x)

    # base B
    PB.set_pos(PA, 0 * B.x)
    Bcm.set_pos(PB, (L_B/2) * B.x)
    QB.set_pos(PB, L_B * B.x)

    # base C
    R.set_pos(QB, -L_C * C.x)
    Ccm.set_pos(R, (L_C/2) * C.x)
    QC.set_pos(R, L_C * C.x)
    
    # force(translation) corps A
    FA = f_rox * N.x + f_roy * N.y + f_ga * N.x + -f_rpx * N.x + -f_rpy * N.y
    FA_x = sp.Eq((me.dot(N.x, FA)), 0)
    FA_y = sp.Eq((me.dot(N.y, FA)), 0)

    # force(translation) corps B
    FB = f_rpx * N.x + f_rpy * N.y + f_gb * N.x + f_rqx * N.x + f_rqy * N.y
    FB_x = sp.Eq((me.dot(N.x, FB)), 0)
    FB_y = sp.Eq((me.dot(N.y, FB)), 0)

    # force(translation) corps C
    FC = -f_rqx * N.x + -f_rqy * N.y + f_gc * N.x + f_rrx * N.x + f_rry * N.y
    FC_x = sp.Eq((me.dot(N.x, FC)), 0)
    FC_y = sp.Eq((me.dot(N.y, FC)), 0)

    # moment(rotation) corps A
    r_awo = PA.pos_from(O)
    r_Acmwo = Acm.pos_from(O)

    M_ro = r_awo.cross(-f_rpx * N.x) + r_awo.cross(-f_rpy * N.y) + r_Acmwo.cross(f_ga * N.x)
    M_ro_z = sp.Eq((me.dot(N.z, M_ro)), 0)

    # moment(rotation) corps B
    r_qwp = QB.pos_from(PB)
    r_Bcmwp = Bcm.pos_from(PB)

    M_rp = r_qwp.cross(f_rqx * N.x) + r_qwp.cross(f_rqy * N.y) + r_Bcmwp.cross(f_gb * N.x)
    M_rp_z = sp.Eq((me.dot(N.z, M_rp)), 0)

    # moment(rotation) corps C
    r_qwr = QC.pos_from(R)
    r_Ccmwr = Ccm.pos_from(R)

    M_rr = r_qwr.cross(-f_rqx * N.x) + r_qwr.cross(-f_rqy * N.y) + r_Ccmwr.cross(f_gc * N.x)
    M_rr_z = sp.Eq((me.dot(N.z, M_rr)), 0)

    # vecteur de boucle
    r_PwO = PA.pos_from(O)
    r_QwP = QB.pos_from(PB)
    r_RwQ = R.pos_from(QB)
    r_OwR = O.pos_from(R)

    B = r_PwO + r_QwP + r_RwQ + r_OwR

    equation_x = sp.Eq((B.dot(N.x)), 0)
    equation_y = sp.Eq((B.dot(N.y)), 0)

    # print(B)
    print("1. FA_x =", FA_x)
    print("2. FA_y =", FA_y)
    print("3. FB_x =", FB_x)
    print("4. FB_y =", FB_y)
    print("5. FC_x =", FC_x)
    print("6. FC_y =", FC_y)
    print("7. M_ro_z =", M_ro_z)
    print("8. M_rp_z =", M_rp_z)
    print("9. M_rr_z =", M_rr_z)
    print("10. equation_x =", equation_x)
    print("11. equation_y =", equation_y)

    # 3. FB_x   = Eq(F_rPx - F_rQx + 196.0, 0)
    # 4. FB_y   = Eq(F_rPy - F_rQy, 0)
    # 5. FC_x   = Eq(F_rQx - F_rRx + 196.0, 0)
    # 6. FC_y   = Eq(F_rQy - F_rRy, 0)
    # 8. M_B_z  = Eq(2*F_rQx*sin(qB) - 2*F_rQy*cos(qB) - 196.0*sin(qB), 0)
    # 9. M_C_z  = Eq(-2*F_rQx*sin(qC) + 2*F_rQy*cos(qC) - 196.0*sin(qC), 0)

    # 3. FB_x = Eq(f_rpx + f_rqx + 196.2, 0)
    # 4. FB_y = Eq(f_rpy + f_rqy, 0)
    # 5. FC_x = Eq(-f_rqx + f_rrx + 196.2, 0)
    # 6. FC_y = Eq(-f_rqy + f_rry, 0)
    # 8. M_rp_z = Eq(-2*f_rqx*sin(qB) + 2*f_rqy*cos(qB) - 196.2*sin(qB), 0)
    # 9. M_rr_z = Eq(2*f_rqx*sin(qC) - 2*f_rqy*cos(qC) - 196.2*sin(qC), 0)


    sol = sp.nsolve([FA_x, FA_y, FB_x, FB_y, FC_x, FC_y, M_ro_z, M_rp_z, M_rr_z, equation_x, equation_y],
            [qA, qB, qC, f_rox, f_roy, f_rpx, f_rpy, f_rqx, f_rqy, f_rrx, f_rry],
            [-0.2, 1.0, 1.0, 10, 10, 10, 10, 10, 10, 10, 10])
    
    print(sol)



if __name__ == "__main__":
    main()



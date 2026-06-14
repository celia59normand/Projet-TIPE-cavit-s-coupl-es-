import numpy as np
import matplotlib.pyplot as plt
from matplotlib.widgets import Slider

### paramètres ###

s=np.pi*((1.8e-2)/2)**2 #m^2
c=340           ## m/s
rho=1.293  ## kg/m^3
C=1e-4

F0=1  ## amplitude de l'excitation

f=np.linspace(0.01, 300, 5000)
omega=f*(2*np.pi)

def calcul_comp(n, l, h, V):

    ### paramètres système ###
    K=((c**2)*rho*(s**2))/V
    M=rho*l*s
    m=rho*h*s
    
    f_a = None
    f_s = None
    
    if n==2:
        f_a=np.sqrt(K/M)/(2*np.pi)
        f_s=np.sqrt(K*(m+2*M)/(M*m))/(2*np.pi)

    ### matrices de zeros ###
    K_mat=np.zeros((n+1,n+1))
    C_mat=np.zeros((n+1,n+1))
    M_mat=np.zeros((n+1,n+1))

    ### matrice de raideur ###
    for i in range(n+1):
        K_mat[i,i]=2*K
        if i!=0:
            K_mat[i,i-1]=-K
        if i!=n:
            K_mat[i,i+1]=-K
        if i==0 or i==n:
            K_mat[i,i]=K

    ### matrice amortissement ###
    for i in range(n+1):
        C_mat[i,i] =2*C
        if i!=0:
            C_mat[i,i-1]=-C
        if i != n:
            C_mat[i,i+1]=-C
        if i==0 or i==n:
            C_mat[i,i]=C

    ### matrice masse ###
    for i in range(n+1):
        if i==0 or i==n:
            M_mat[i,i] =M
        else :
            M_mat[i,i]=m

    U0_valeurs = []
    U1_valeurs = []

    for w in omega:
        A = np.array(K_mat + 1j*w*C_mat - w**2*M_mat,dtype=complex)
        B = np.array([F0 if i == 0 else 0 for i in range(n+1)],dtype=complex)
        
        U = np.linalg.solve(A, B)

        U0_valeurs.append(U[0])
        U1_valeurs.append(U[1])

    U0_valeurs = np.array(U0_valeurs)
    U1_valeurs = np.array(U1_valeurs)

    comp = np.abs(U0_valeurs - U1_valeurs)

    return comp, f_a, f_s

### valeurs initales des variables ###

n0 = 2
l0 = 5e-2
h0 = 14e-2
V0 = 122e-5

comp0 = calcul_comp(n0, l0, h0, V0)[0]
comp0_eff = calcul_comp(n0, l0 + 0.011, h0 + 0.011, V0)[0]
fig, ax = plt.subplots(figsize=(10, 6))
plt.subplots_adjust(left=0.15, bottom=0.35) #pour éviter la superpositions des sliders et du graphe

(line,) = ax.plot(f, comp0, linewidth=2) #on stocke line pour pouvoir ensuite modifier le graphe
(line_eff,) = ax.plot(f, comp0_eff, linewidth=2)
#vline_f1 = ax.axvline(54, linestyle='--', color='navy',linewidth=1)
#vline_f2 = ax.axvline(106, linestyle='--', color='navy',linewidth=1)
#vline_f3 = ax.axvline(127, linestyle='--', color='navy',linewidth=1)

ax_n = plt.axes([0.2, 0.25, 0.65, 0.03])     #positionne les sliders 
ax_l = plt.axes([0.2, 0.20, 0.65, 0.03])
ax_h = plt.axes([0.2, 0.15, 0.65, 0.03])
ax_V = plt.axes([0.2, 0.10, 0.65, 0.03])

slider_n = Slider(
    ax=ax_n,
    label='$n$',
    valmin=1,
    valmax=10,
    valinit=n0,
    valstep=1            #permet d'avancer de 1 en 1
    )

slider_l = Slider(
    ax=ax_l,
    label='$\ell (m)$',
    valmin=1e-2,
    valmax=30e-2,
    valinit=l0
)

slider_h = Slider(
    ax=ax_h,
    label='$h (m)$',
    valmin=1e-2,
    valmax=30e-2,
    valinit=h0
)

slider_V = Slider(
    ax=ax_V,
    label='$V (m^3)$',
    valmin=50e-5,
    valmax=900e-5,
    valinit=V0
)

vline_a = None
vline_s = None
vline_a_eff = None
vline_s_eff = None

ax.set_xlabel(r'Fréquence $f$ (Hz)')
ax.set_ylabel(r'Amplitude $|u_1-u_0|$ (m)')
ax.set_title("Amplitude en fonction de f")
ax.grid(True)

def update(val):

    n = int(slider_n.val)  #slider_n.val renvoie un float
    l = slider_l.val
    h = slider_h.val
    V = slider_V.val

    comp,f_a,f_s = calcul_comp(n, l, h, V)
    comp_eff,f_a_eff,f_s_eff = calcul_comp(n, l + 0.011, h + 0.011, V)
    
    global vline_a, vline_s,vline_a_eff, vline_s_eff
    
    if vline_a is not None:
        vline_a.remove()
        vline_a = None

    if vline_s is not None:
        vline_s.remove()
        vline_s = None
        
    if vline_a_eff is not None:
        vline_a_eff.remove()
        vline_a_eff = None

    if vline_s_eff is not None:
        vline_s_eff.remove()
        vline_s_eff = None

    line.set_ydata(comp)
    line_eff.set_ydata(comp_eff) #actualise les données de la courbe

    ax.relim()            #recalcule les bornes
    ax.autoscale_view()   #redimmensionne l'affichage

    if n == 2:
        vline_a = ax.axvline(f_a, linestyle='--', color='navy',linewidth=1)
        vline_s = ax.axvline(f_s, linestyle='--', color='navy',linewidth=1)
        vline_a_eff = ax.axvline(f_a_eff, linestyle='--', color='chocolate',linewidth=1)
        vline_s_eff = ax.axvline(f_s_eff, linestyle='--', color='chocolate',linewidth=1)
        print('f_a_eff =',f_a_eff,'/s et f_s_eff =', f_s_eff,'/s')

    fig.canvas.draw_idle()  #fait apparaitre les modificatons

slider_n.on_changed(update)  #quand le slider bouge on exécute la fonction update
slider_l.on_changed(update)  # on.changed détecte les modifications des sliders
slider_h.on_changed(update)
slider_V.on_changed(update)

plt.show()
    

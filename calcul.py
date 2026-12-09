# %%
import numpy as np

# %%
############################################
#                  DATA
############################################
L = 2993.5
a = np.array([0.599, 0.608, 1.196])

A = np.array([[3.8, 4.4, 3.95, 3.5, 3.8], [6.1, 6.6, 6.5, 6.7, 7], [9.95, 9.9, 9.85, 10.2, 9.8], [12.2, 12.2, 13.55, 12.45, 12.95]])
B = np.array([[3.8, 4.1, 3.5, 3.7, 4.4], [9.9, 9, 9.15, 9.4, 8.8], [12.6, 13.8, 12.7, 13.3, 13.1], [16.4, 16.5, 16.1, 16.8, 15.75]])
C = np.array([[1.6, 1.8, 2.1, 1.9, 1.8], [3.55, 3.6, 3.9, 4, 3.4], [5.3, 5.1, 5.7, 5.4, 5.75], [7.1, 7, 6.6, 7.24, 7.15]])

def longueur_onde(x,m,a):
    """
    Fonction qui calcule la longueur d'onde (en nm) en fonction de la position x, du mode m et de l'interfente a.
    """
    return (a*x)/(m*L)*10**6

def longueur_onde_par_test(X,a):
    Lambda = np.zeros((len(X),len(X[0])))
    for i in range(len(X)):
        Lambda[i] = longueur_onde(X[i],i+1,a)
    return Lambda

# %%
lambda_A = longueur_onde_par_test(A,a[0])
lambda_B = longueur_onde_par_test(B,a[1])
lambda_C = longueur_onde_par_test(C,a[2])

print("Longueurs d'onde pour A :\n", lambda_A)
print("\nLongueurs d'onde pour B :\n", lambda_B)
print("\nLongueurs d'onde pour C :\n", lambda_C)

mean_lambda_A = np.mean(lambda_A, axis=1)
mean_lambda_B = np.mean(lambda_B, axis=1)
mean_lambda_C = np.mean(lambda_C, axis=1)
print("\nLongueurs d'onde moyennes pour A :\n", mean_lambda_A)
print("\nLongueurs d'onde moyennes pour B :\n", mean_lambda_B)
print("\nLongueurs d'onde moyennes pour C :\n", mean_lambda_C)

# %%
############################################
#           Incertitude type A
############################################

def uA_lambda(Lambda):
    return np.std(Lambda, axis=1, ddof=1) / np.sqrt(Lambda.shape[1])

uA_lambda_A = uA_lambda(lambda_A)
uA_lambda_B = uA_lambda(lambda_B)
uA_lambda_C = uA_lambda(lambda_C)
print("\nuA des longueurs d'onde pour A :\n", uA_lambda_A)
print("\nuA des longueurs d'onde pour B :\n", uA_lambda_B)
print("\nuA des longueurs d'onde pour C :\n", uA_lambda_C)

# %%
############################################
#           Incertitude type B
############################################
uBa = 0.001
uBx = (0.05*2)/np.sqrt(12)
uBL = uBx

def uB_lambda(Lambda,X,a):
    uB_lambda = np.zeros(len(Lambda))
    for i in range(len(Lambda)):
        uB_lambda[i] = np.sqrt((uBa/a)**2 + (uBx/X[i].mean())**2 + (uBL/L)**2)*Lambda[i].mean()
    return uB_lambda

# %%
uB_lambda_A = uB_lambda(lambda_A,A,a[0])
uB_lambda_B = uB_lambda(lambda_B,B,a[1])
uB_lambda_C = uB_lambda(lambda_C,C,a[2])
print("\nIncertitudes type B pour A :\n", uB_lambda_A)
print("\nIncertitudes type B pour B :\n", uB_lambda_B)
print("\nIncertitudes type B pour C :\n", uB_lambda_C)

# %%
############################################
#           Incertitude type C
############################################

def uC_lambda(uA_lambda,uB_lambda):
        return np.sqrt(uA_lambda**2 + uB_lambda**2)

uC_lambda_A = uC_lambda(uA_lambda_A,uB_lambda_A)
uC_lambda_B = uC_lambda(uA_lambda_B,uB_lambda_B)
uC_lambda_C = uC_lambda(uA_lambda_C,uB_lambda_C)
print("\nIncertitudes type C pour A :\n", uC_lambda_A)
print("\nIncertitudes type C pour B :\n", uC_lambda_B)
print("\nIncertitudes type C pour C :\n", uC_lambda_C)
k = 2
# %%
def uC_lambda_elargie(uA_lambda,uB_lambda,k):
        return k * uC_lambda(uA_lambda,uB_lambda)

uC_lambda_elargie_A = uC_lambda_elargie(uA_lambda_A,uB_lambda_A,2)
uC_lambda_elargie_B = uC_lambda_elargie(uA_lambda_B,uB_lambda_B,2)
uC_lambda_elargie_C = uC_lambda_elargie(uA_lambda_C,uB_lambda_C,2)
print("\nIncertitudes type C élargie pour A :\n", uC_lambda_elargie_A)
print("\nIncertitudes type C élargie pour B :\n", uC_lambda_elargie_B)
print("\nIncertitudes type C élargie pour C :\n", uC_lambda_elargie_C)


# %%
##################################################
#           GRAPHES (collab Claude and Me)
##################################################
import matplotlib.pyplot as plt
import numpy as np

SAVE = False
OUT_DIR = "figures"


# ---------- Incertitude de type B, par source (en nm) ----------
def uB_composantes(Lambda, X, a):
    lam = Lambda.mean(axis=1)
    return {
        "$u_B(a)$":        (uBa / a) * lam,
        "$u_B(x)$": (uBx / X.mean(axis=1)) * lam,
        "$u_B(L)$":        (uBL / L) * np.ones(len(lam)) * lam,
    }

# ---------- Rassemblement des résultats ----------
def construit_resultats(echantillons):
    """echantillons = {"A": (Lambda, X, a), ...} -> dict de contributions"""
    noms = []
    comp = {"$u_A(\\lambda)$": [], "$u_B(a)$": [], "$u_B(x)$": [], "$u_B(L)$": []}
    for nom, (Lambda, X, a) in echantillons.items():
        uA = uA_lambda(Lambda)
        uB = uB_composantes(Lambda, X, a)
        for i in range(len(Lambda)):
            noms.append(f"{nom} (m={i+1})")
            comp["$u_A(\\lambda)$"].append(uA[i])
            for k, v in uB.items():
                comp[k].append(v[i])
    comp = {k: np.array(v) for k, v in comp.items()}
    uC = np.sqrt(sum(v**2 for v in comp.values()))
    return noms, comp, uC

# %%
# ---------- Tracé ----------
def trace_histo(echantillons):
    noms, comp, uC = construit_resultats(echantillons)

    X = np.arange(len(noms))
    cols = ["#4c72b0", "#dd8452", "#55a868", "#c44e52"]

    # FIGURE 1 : contributions en nm
    fig1, ax1 = plt.subplots(figsize=(9, 5))
    w = 0.2
    for j, (nom, v) in enumerate(comp.items()):
        ax1.bar(X + (j - 1.5) * w, v, w, label=nom, color=cols[j])
    ax1.plot(X, uC, "k_", ms=14, mew=2, label=r"$u_C$")

    ax1.set_ylabel(r"Contribution à $u(\lambda)$ (nm)")
    ax1.set_title(r"Contributions à l'incertitude-type sur $\lambda$")
    ax1.set_xticks(X)
    ax1.set_xticklabels(noms, rotation=45, ha="right", fontsize=9)
    ax1.grid(axis="y", alpha=0.3)
    ax1.legend(fontsize=8)
    fig1.tight_layout()

    # FIGURE 2 : part de la variance en %, barres séparées
    fig2, ax2 = plt.subplots(figsize=(9, 5))
    var = np.array([v**2 for v in comp.values()])
    part = 100 * var / var.sum(axis=0)

    w = 0.2
    for j, nom in enumerate(comp):
        ax2.bar(X + (j - 1.5) * w, part[j], w, label=nom, color=cols[j])

    ax2.set_ylabel(r"Part de $u_C^2$ (%)")
    ax2.set_title("Part de chaque source dans la variance")
    ax2.set_xticks(X)
    ax2.set_xticklabels(noms, rotation=45, ha="right", fontsize=9)
    ax2.set_ylim(0, 100)
    ax2.grid(axis="y", alpha=0.3)
    ax2.legend(fontsize=8, loc="upper right")
    fig2.tight_layout()

    if SAVE:
        fig1.savefig(f"{OUT_DIR}/histogramme_contributions.svg")
        fig2.savefig(f"{OUT_DIR}/histogramme_variance.svg")
    plt.show()

# %%
# ---------- Appel ----------
trace_histo({
    "A": (lambda_A, A, a[0]),
    "B": (lambda_B, B, a[1]),
    "C": (lambda_C, C, a[2]),
})

# %%
def trace_resultats(echantillons, lam_ref=None):
    fig, ax = plt.subplots(figsize=(9, 5))
    noms, comp, uC = construit_resultats(echantillons)
    lam = np.concatenate([Lambda.mean(axis=1) for Lambda, _, _ in echantillons.values()])
    U = 2 * uC
    X = np.arange(len(noms))

    couleurs = ["#4c72b0"] * 4 + ["#dd8452"] * 4 + ["#55a868"] * 4
    for i in range(len(X)):
        ax.errorbar(X[i], lam[i], yerr=U[i], fmt="o", capsize=4, color=couleurs[i])

    if lam_ref is not None:
        for nom, ref in lam_ref.items():
            idx = [i for i, n in enumerate(noms) if n.startswith(nom)]
            ax.hlines(ref, min(idx) - 0.4, max(idx) + 0.4, colors="k", linestyles="--", label="$\\lambda_{réf."+f"{nom}"+"}$")

    ax.hlines(632.8, 0 - 0.4, 11 + 0.4, colors="r", linestyles="-", label="$\\lambda_{th}$")
    ax.set_ylabel(r"$\lambda$ (nm)")
    ax.set_title(r"Longueurs d'onde mesurées, $\lambda \pm U$ ($k=2$)")
    ax.set_xticks(X)
    ax.set_xticklabels(noms, rotation=45, ha="right", fontsize=9)
    ax.grid(axis="y", alpha=0.3)
    if lam_ref is not None:
        ax.legend(fontsize=8)
    fig.tight_layout()
    if SAVE:
        fig.savefig(f"{OUT_DIR}/traces_résultats.svg")
    plt.show()


# %%
# ---------- Appel ----------
lam_ref = {"A": mean_lambda_A.mean(), "B": mean_lambda_B.mean(), "C": mean_lambda_C.mean()}

trace_resultats({
    "A": (lambda_A, A, a[0]),
    "B": (lambda_B, B, a[1]),
    "C": (lambda_C, C, a[2])
}, lam_ref=lam_ref)

# %%
##################################################
#     FIGURE D'INTERFÉRENCE (franges + diffraction)
##################################################
from matplotlib.colors import LinearSegmentedColormap


def trace_young(lam, a_fentes, b_fente, L_ecran, xlim_mm=50, nom_fichier=None):
    """
    Trace les franges de Young dans la tache de diffraction.
    Toutes les grandeurs sont en mètres.
    """
    x = np.linspace(-0.1, 0.1, 4000)   # position sur l'écran (m)

    # interférence : cos^2(pi a x / lam L)  -> franges
    # diffraction  : sinc^2(pi b x / lam L) -> enveloppe (np.sinc(u) = sin(pi u)/(pi u))
    interf = np.cos(np.pi * a_fentes * x / (lam * L_ecran)) ** 2
    diffr = np.sinc(b_fente * x / (lam * L_ecran)) ** 2
    I = interf * diffr

    i_fr = lam * L_ecran / a_fentes              # interfrange
    larg_tache = 2 * lam * L_ecran / b_fente     # largeur de la tache centrale
    N = larg_tache / i_fr                        # ~ nombre de franges dans la tache

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(11, 7), sharex=True,
                                   gridspec_kw={"height_ratios": [1, 2]})

    # ---------- Image de l'écran ----------
    cmap_white_red = LinearSegmentedColormap.from_list("white_red", ["white", "red"])
    y = np.linspace(-1, 1, 200)[:, None]     # hauteur (u.a.)
    sigma = 0.40                              # taille verticale du faisceau
    ecran = I[None, :] * np.exp(-(y / sigma) ** 2)
    ax1.imshow(ecran, extent=[x[0] * 1e3, x[-1] * 1e3, 0, 1], cmap=cmap_white_red,
               aspect="auto", vmin=0, vmax=1)
    ax1.set_yticks([])
    ax1.set_title("Aspect de l'écran : franges d'interférence dans la tache de diffraction")

    # ---------- Profil d'intensité ----------
    ax2.plot(x * 1e3, I, color="C3", label="intensité : $I(x)$")
    ax2.plot(x * 1e3, diffr, "--", color="C0",
             label="enveloppe de diffraction : \n"
                   r"$\left(\frac{\sin\beta}{\beta}\right)^2$, "
                   r"avec $\beta = \frac{\pi b x}{\lambda L}$")
    ax2.fill_between(x * 1e3, I, color="C3", alpha=0.15)
    ax2.set_xlabel("x (mm)")
    ax2.set_ylabel("$I/I_0$")
    ax2.grid(alpha=0.3)
    ax2.legend(loc="upper right", fontsize=12)

    # annotation de l'interfrange
    ax2.annotate("", xy=(i_fr * 1e3, 1.05), xytext=(0, 1.05),
                 arrowprops=dict(arrowstyle="<->"))
    ax2.text(i_fr * 1e3 / 2, 1.08, f"i = {i_fr*1e3:.1f} mm", ha="center")
    ax2.set_ylim(0, 1.2)
    ax2.set_xlim(-xlim_mm, xlim_mm)

    fig.suptitle(f"Fentes de Young : a = {a_fentes*1e6:.0f} µm, b = {b_fente*1e6:.0f} µm, "
                 f"λ = {lam*1e9:.1f} nm, L = {L_ecran:.2f} m  (≈ {N:.0f} franges dans la tache)")
    fig.tight_layout()
    if SAVE and nom_fichier:
        fig.savefig(f"{OUT_DIR}/{nom_fichier}.svg")
    plt.show()

# %%
# ---------- Appel :
b_fente = 100e-6   # largeur de fente (m) : 100 µm estimer à partir du nombre de
                   # franges visibles dans la tache de diffraction lors de l'expérience
trace_young(lam=632.8e-9, a_fentes=a[0]*1e-3, b_fente=b_fente, L_ecran=L*1e-3,
            nom_fichier="franges_A")

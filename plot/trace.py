import pandas as pd
import matplotlib.pyplot as plt


def tracer(nom_csv, titre, nom_png, t_max=None):
    df = pd.read_csv(nom_csv)
    if t_max is not None:
        df = df[df["t"] <= t_max]

    fig, ax = plt.subplots(4, 1, figsize=(8, 11), sharex=True)
    fig.suptitle(titre)

    ax[0].plot(df["t"], df["n"])
    ax[0].set_ylabel("Puissance relative n")

    ax[1].plot(df["t"], df["T_comb"], label="T combustible moyenne")
    ax[1].plot(df["t"], df["T_centre_max"], label="T centre pastille max")
    ax[1].set_ylabel("T (°C)")
    ax[1].legend()

    ax[2].plot(df["t"], df["T_mod"], label="T modérateur moyenne")
    ax[2].plot(df["t"], df["T_sortie"], label="T sortie canal")
    ax[2].set_ylabel("T (°C)")
    ax[2].legend()

    ax[3].plot(df["t"], df["DNBR"], label="DNBR min")
    ax[3].axhline(1.3, color="red", linestyle="--", label="limite 1.3")
    ax[3].set_ylabel("DNBR")
    ax[3].set_xlabel("t (s)")
    ax[3].legend()

    for a in ax:
        a.grid()
    plt.tight_layout()
    plt.savefig(nom_png)
    plt.close()
    print(nom_png, "ecrit")


tracer("insertion.csv", "Insertion de 0.1 beta", "insertion.png")
tracer("ejection.csv", "Ejection de grappe (0.8 beta)", "ejection.png", t_max=1.)
tracer("perte_debit.csv", "Perte de débit + arrêt d'urgence à 1 s", "perte_debit.png")
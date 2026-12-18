import pandas as pd
import matplotlib.pyplot as plt

df = pd.read_csv("couple.csv")
fig, ax = plt.subplots(3, 1, figsize=(8, 9), sharex=True)

ax[0].plot(df["t"], df["n"])
ax[0].set_ylabel("Puissance relative n")

ax[1].plot(df["t"], df["T_comb"], label="T combustible moyenne")
ax[1].plot(df["t"], df["T_centre_max"], label="T centre pastille max")
ax[1].set_ylabel("T (°C)")
ax[1].legend()

ax[2].plot(df["t"], df["T_mod"], label="T modérateur moyenne")
ax[2].plot(df["t"], df["T_sortie"], label="T sortie canal")
ax[2].set_ylabel("T (°C)")
ax[2].set_xlabel("t (s)")
ax[2].legend()

for a in ax:
    a.grid()
plt.tight_layout()
plt.savefig("couple.png")
plt.show()
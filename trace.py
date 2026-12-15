import pandas as pd
import matplotlib.pyplot as plt

d = pd.read_csv("transitoire.csv")

fig, (ax1, ax2, ax3) = plt.subplots(3, 1, sharex=True, figsize=(7, 8))

ax1.plot(d["t"], d["n"])
ax1.set_ylabel("Puissance relative n")
ax1.grid(True)

ax2.plot(d["t"], d["T_comb"], color="tab:red")
ax2.set_ylabel("T combustible (°C)")
ax2.grid(True)

ax3.plot(d["t"], d["T_mod"], color="tab:blue")
ax3.set_ylabel("T eau (°C)")
ax3.set_xlabel("Temps (s)")
ax3.grid(True)

plt.tight_layout()
plt.savefig("transitoire.png", dpi=150)
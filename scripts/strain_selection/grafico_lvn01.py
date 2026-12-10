import matplotlib.pyplot as plt

datos = [  # linaje, S, D, F, M
    ("bacillaceae_odb12 (n=617)", 69.9, 0.8, 20.9, 8.4),
    ("bacillales_odb12 (n=429)", 70.4, 1.2, 21.7, 6.8),
    ("bacillus_odb12 (n=778)", 71.0, 0.8, 21.6, 6.7),
]
etiquetas = [d[0] for d in datos]
capas = [
    ("Completos, una copia (S)", 1, "#56B4E9"),
    ("Completos, duplicados (D)", 2, "#3492C7"),
    ("Fragmentados (F)", 3, "#F0E442"),
    ("Ausentes (M)", 4, "#F04442"),
]

fig, ax = plt.subplots(figsize=(8, 3.5))
izq = [0] * len(datos)
for nombre, i, color in capas:
    vals = [d[i] for d in datos]
    ax.barh(etiquetas, vals, left=izq, label=nombre, color=color)
    izq = [l + v for l, v in zip(izq, vals)]

for y, d in enumerate(datos):
    ax.text(1, y, f"C: {d[1] + d[2]:.1f}%", va="center", fontsize=9)

ax.invert_yaxis()
ax.set_xlim(0, 100)
ax.set_xlabel("% de BUSCOs")
ax.set_title("BUSCO: ensamblaje ASM331225v1 (GCA_003312255.1)")
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.25), ncol=2, frameon=False)
plt.tight_layout()
plt.savefig("busco_linajes.png", dpi=200)

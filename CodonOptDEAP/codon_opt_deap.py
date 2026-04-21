import json, os, matplotlib.pyplot as plt
from optimizer_logic import CodonEngine, run_optimization

G_T = "\033[92m"; Y_T = "\033[93m"; R_T = "\033[91m"; RESET = "\033[0m"; BOLD = "\033[1m"

def load_sequences():
    # incarcarea secventelor proteice din fisierul JSON
    with open('sequences.json', 'r') as f:
        return json.load(f)["proteine_disponibile"]

def plot_evolution(log, hex_color, status):
    # graficul evolutiei optimizarii a fitness-ului pe generatii
    max_values = log.select("max")
    smooth_line = [max(max_values[:i+1]) for i in range(len(max_values))]

    plt.figure(figsize=(10, 5))
    plt.plot(smooth_line, color=hex_color, linewidth=3, label="Curba de Adaptare")
    plt.fill_between(range(len(smooth_line)), smooth_line, color=hex_color, alpha=0.1)

    plt.title(f"Evolutie Optimizare - {status}", fontsize=14, color=hex_color, fontweight='bold')
    plt.xlabel("Generatii (Evolutie)"); plt.ylabel("Scor Fitness (Balansat)")

    plt.ylim(min(smooth_line) - 0.05, max(smooth_line) + 0.05)
    plt.grid(True, linestyle='--', alpha=0.5); plt.legend(); plt.show()

def main():
    if os.name == 'nt': os.system('')
    proteine = load_sequences()
    print(f"{BOLD}=== CODON OPTIMIZER ==={RESET}\n")
    for p in proteine: print(f"{p['id']}. {p['nume']}")

    choice = int(input("\nAlege proteina (ID): "))
    selected = proteine[choice-1]

    # optimizare
    engine = CodonEngine(selected["secventa"])
    best_ind, log = run_optimization(engine)

    # rezultate finale
    cai = engine.get_cai(best_ind)
    risk = engine.predict_mutation_risk(best_ind)
    dna = "".join(best_ind)
    gc = (dna.count("G") + dna.count("C")) / len(dna)

    # status in functie de risc
    if risk >= 40:
        c_term, c_hex, status = R_T, "#d62728", "RISC RIDICAT"
    elif risk >= 20:
        c_term, c_hex, status = Y_T, "#fdb813", "RISC MODERAT"
    else:
        c_term, c_hex, status = G_T, "#2ca02c", "SIGUR (ROBUST)"

    print("-" * 55)
    print(f"Eficiență CAI Finală: {BOLD}{cai:.4f}{RESET}")
    print(f"Conținut GC Final:    {BOLD}{gc*100:.2f}%{RESET} (Ideal: 50%)")
    print(f"Risc Medical:         {c_term}{risk:.2f}%{RESET}")
    print(f"STATUS FINAL:         {c_term}{BOLD}{status}{RESET}")
    print("-" * 55)

    plot_evolution(log, c_hex, status)

if __name__ == "__main__": main()
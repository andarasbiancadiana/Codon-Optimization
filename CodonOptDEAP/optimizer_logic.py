import random, math, json
from deap import base, creator, tools, algorithms

# incarcarea datelor biologice
with open('biological_data.json', 'r') as f:
    BIO_DATA = json.load(f)

# crearea claselor pentru DEAP daca nu exista deja
if not hasattr(creator, "FitnessMax"):
    creator.create("FitnessMax", base.Fitness, weights=(1.0,))
if not hasattr(creator, "Individual"):
    creator.create("Individual", list, fitness=creator.FitnessMax)

class CodonEngine:
    def __init__(self, aa_sequence, host="E_COLI"):
        # initializarea datelor gazda
        self.aa_sequence = aa_sequence
        self.host_data = BIO_DATA["codon_tables"][host]
        self.synonymous = self.host_data["synonymous"]
        self.usage = self.host_data["usage"]
        self.max_usage = {aa: max(self.usage[c] for c in codons) for aa, codons in self.synonymous.items()}
        self.codon_to_aa = {c: aa for aa, codons in self.synonymous.items() for c in codons}

    def get_cai(self, individual):
        # calcularea CAI
        wi = [self.usage[c] / self.max_usage[self.codon_to_aa[c]] for c in individual]
        return math.exp(sum(math.log(w) for w in wi) / len(wi))

    def evaluate(self, individual):
        # evaluarea fitness-ului
        dna = "".join(individual)
        cai_val = self.get_cai(individual)

        # penalizare GC
        gc_content = (dna.count("G") + dna.count("C")) / len(dna)
        gc_penalty = abs(gc_content - 0.50) * 2.0

        forbidden_penalty = 0
        bad_motifs = ["AAAAAA", "GGGGGG", "CCCCCC", "TTTTTT"]
        for motif in bad_motifs:
            if motif in dna:
                forbidden_penalty += 0.1

        return (cai_val - gc_penalty - forbidden_penalty,)

    def predict_mutation_risk(self, individual):
        # predictia riscului de mutatie (codoni sensibili)
        risk_matrix = BIO_DATA["mutation_risk_matrix"]
        problems = 0
        for i, codon in enumerate(individual):
            aa = self.aa_sequence[i]
            is_bad = False
            for pos in range(3):
                for b in "ATGC":
                    if b == codon[pos]: continue
                    m_c = list(codon); m_c[pos] = b
                    new_aa = self.codon_to_aa.get("".join(m_c), "STOP")
                    if new_aa != aa:
                        if risk_matrix.get(f"{aa}-{new_aa}", risk_matrix.get(f"{new_aa}-{aa}", 0)) >= 100:
                            is_bad = True; break
                if is_bad: break
            if is_bad: problems += 1
        return (problems / len(self.aa_sequence)) * 100

def run_optimization(engine):
    # configurarea DEAP
    toolbox = base.Toolbox()
    toolbox.register("individual", tools.initIterate, creator.Individual, lambda: [random.choice(engine.synonymous[aa]) for aa in engine.aa_sequence])
    toolbox.register("population", tools.initRepeat, list, toolbox.individual)
    toolbox.register("evaluate", engine.evaluate)
    toolbox.register("mate", tools.cxTwoPoint)
    toolbox.register("mutate", lambda ind: (tools.mutShuffleIndexes(ind, 0.05)[0],))
    toolbox.register("select", tools.selTournament, tournsize=3)

    # populatia initiala
    pop = toolbox.population(n=80)
    hof = tools.HallOfFame(1)
    stats = tools.Statistics(lambda ind: ind.fitness.values[0])
    stats.register("max", max)

    # 50 de generatii
    pop, log = algorithms.eaSimple(pop, toolbox, cxpb=0.8, mutpb=0.2, ngen=50, stats=stats, halloffame=hof, verbose=False)
    return hof[0], log
import numpy as np
import pandas as pd
from itertools import combinations_with_replacement

# LOAD DATA
df = pd.read_csv("merged_nudat_data.csv")

# STABLE HL LIMIT
hl_limit = 3e13 # seconds

# CONVERT HALFLIFE TO SECONDS (NAN FOR NON-NUMERIC)
def parse_halflife(val):
    try:
        return float(val)
    except:
        return np.nan

df["halflife_sec"] = df["halflife"].apply(parse_halflife)
df["log_halflife"] = np.log10(df["halflife_sec"])

# BUILD SYMBOL -> Z MAPPING FROM DATAFRAME
symbol_to_z = df.dropna(subset=["z"]).drop_duplicates(subset=["symbol"])[["symbol", "z"]].set_index("symbol")["z"].to_dict()
symbol_to_z = {k: int(v) for k, v in symbol_to_z.items()}
z_to_symbol = {v: k for k, v in symbol_to_z.items()}

# HELPER: CHECK IF A NUCLEUS IS STABLE
def is_stable(nuc):
    try:
        hl = nuc.halflife_sec
        return nuc.halflife == "STABLE" or (not np.isnan(hl) and hl > hl_limit)
    except:
        return False

# HELPER: FORMAT NUCLEUS NAME WITH OPTIONAL HALF-LIFE
def format_nuc(nuc):
    name = f"{nuc.a}-{nuc.symbol}"
    if not is_stable(nuc):
        hl = nuc.halflife_sec
        if hl >= 3600:
            hl_str = f"{hl/3600:.2f} hrs"
        elif hl >= 60:
            hl_str = f"{hl/60:.2f} mins"
        else:
            hl_str = f"{hl:.2f} s"
        name += f" ({hl_str})"
    return name

# HELPER: RESOLVE Z INPUT (SYMBOL OR INTEGER)
def resolve_z(prompt):
    raw = input(prompt).strip()
    if raw.isdigit():
        return int(raw), raw
    else:
        key = raw.capitalize()
        if key in symbol_to_z:
            z = symbol_to_z[key]
            print(f"Resolved '{raw}' to Z={z}")
            return z, raw
        else:
            raise ValueError(f"Unrecognised element symbol: '{raw}'")

# HELPER: FIND STABLE+STABLE PAIRS FOR A GIVEN COMPOUND A AND Z
def find_stable_pairs(compound_z, compound_a, df_stable):
    pairs = []
    for nuc1, nuc2 in combinations_with_replacement(df_stable.itertuples(index=False), 2):
        if nuc1.z + nuc2.z == compound_z and nuc1.a + nuc2.a == compound_a:
            pairs.append((nuc1, nuc2))
    return pairs

# ASK USER FOR BEAM TYPE
print("Beam type options:")
print("  1 - Stable beams only")
print("  2 - Stable and radioactive beams")
print("  3 - Radioactive beam species")
beam_choice = input("Select beam type (1/2/3): ").strip()

# ── OPTION 1 & 2: original behaviour ────────────────────────────────────────
if beam_choice in ("1", "2"):

    if beam_choice == "1":
        df_filtered = df[(df["halflife"] == "STABLE") | (df["halflife_sec"] > hl_limit)]
        print("Using stable beams only.")
    else:
        halflife_limit = float(input("Enter minimum half-life limit in seconds for radioactive beams: ").strip())
        df_filtered = df[(df["halflife"] == "STABLE") | (df["halflife_sec"] >= halflife_limit)]
        print(f"Using stable beams and radioactive beams with half-life >= {halflife_limit} seconds.")

    compound_z, _ = resolve_z("\nEnter compound nucleus Z (integer or element symbol, e.g. 'Fe' or '26'): ")
    compound_a_min = int(input("Enter compound nucleus A lower limit: "))
    compound_a_max = int(input("Enter compound nucleus A upper limit: "))

    pairs = []
    for nuc1, nuc2 in combinations_with_replacement(df_filtered.itertuples(index=False), 2):
        z_total = nuc1.z + nuc2.z
        a_total = nuc1.a + nuc2.a
        if z_total == compound_z and compound_a_min <= a_total <= compound_a_max:
            n_radioactive = (0 if is_stable(nuc1) else 1) + (0 if is_stable(nuc2) else 1)
            if n_radioactive <= 1:
                pairs.append((nuc1, nuc2, a_total))

    if pairs:
        print(f"\nCombinations to make Z={compound_z}, A={compound_a_min}–{compound_a_max}:\n")
        pairs_sorted = sorted(pairs, key=lambda x: x[2])
        current_a = None
        for n1, n2, a_tot in pairs_sorted:
            if a_tot != current_a:
                if current_a is not None:
                    print()
                compound_symbol = z_to_symbol.get(compound_z, str(compound_z))
                print(f"  {a_tot}-{compound_symbol}")
                print(f"  {'-' * (len(str(a_tot)) + len(compound_symbol) + 1)}")
                current_a = a_tot
            print(f"  {format_nuc(n1)} + {format_nuc(n2)}")
    else:
        print("No pairs found with the given criteria.")

# ── OPTION 3: radioactive beam species ──────────────────────────────────────
elif beam_choice == "3":

    # GET RADIOACTIVE BEAM NUCLEUS
    beam_z, _ = resolve_z("Enter radioactive beam nucleus Z (integer or element symbol, e.g. 'Fe' or '26'): ")
    beam_a = int(input("Enter radioactive beam nucleus A: "))

    beam_nuc = df[(df["z"] == beam_z) & (df["a"] == beam_a)]
    if beam_nuc.empty:
        raise ValueError(f"Nucleus Z={beam_z}, A={beam_a} not found in database.")
    beam_nuc = beam_nuc.iloc[0]

    if is_stable(beam_nuc):
        print(f"Warning: {beam_a}-{beam_nuc['symbol']} is stable or effectively stable.")

    # STABLE NUCLEI POOL
    df_stable = df[(df["halflife"] == "STABLE") | (df["halflife_sec"] > hl_limit)]

    # SUB-OPTION
    print("\nEnter option:")
    print("  P - Most neutron-deficient stable target for each Z")
    print("  N - Most neutron-rich stable target for each Z")
    print("  A - All stable target nuclei")
    print("  S - All stable targets for a specific element")
    sub_choice = input("Option: ").strip().upper()

    # BUILD TARGET LIST
    if sub_choice == "P":
        targets = df_stable.sort_values("a").groupby("z", as_index=False).first()
        targets = list(targets.itertuples(index=False))

    elif sub_choice == "N":
        targets = df_stable.sort_values("a").groupby("z", as_index=False).last()
        targets = list(targets.itertuples(index=False))

    elif sub_choice == "A":
        targets = list(df_stable.itertuples(index=False))

    elif sub_choice == "S":
        target_z, _ = resolve_z("Enter target element Z (integer or element symbol): ")
        targets = list(df_stable[df_stable["z"] == target_z].itertuples(index=False))
        if not targets:
            print(f"No stable nuclei found for Z={target_z}.")

    else:
        print("Invalid option.")
        targets = []

    # COMPUTE AND PRINT RESULTS
    if targets:
        results = []
        for target in targets:
            compound_a = beam_a + target.a
            compound_z = beam_z + target.z
            compound_symbol = z_to_symbol.get(compound_z, f"Z={compound_z}")
            results.append((compound_z, compound_a, beam_nuc, target, compound_symbol))

        results_sorted = sorted(results, key=lambda x: (x[0], x[1]))

        print(f"\nCompound nuclei from {format_nuc(beam_nuc)}:\n")
        current_compound_z = None
        for comp_z, comp_a, beam, target, comp_sym in results_sorted:
            if comp_z != current_compound_z:
                if current_compound_z is not None:
                    print()
                print(f"  {comp_sym} (Z={comp_z})")
                print(f"  {'-' * (len(comp_sym) + len(str(comp_z)) + 5)}")
                current_compound_z = comp_z

            print(f"  {format_nuc(beam)} + {format_nuc(target)}  -->  {comp_a}-{comp_sym}")

            # FOR P AND N: PRINT STABLE+STABLE ALTERNATIVES FOR THIS COMPOUND NUCLEUS
            if sub_choice in ("P", "N"):
                stable_pairs = find_stable_pairs(comp_z, comp_a, df_stable)
                if stable_pairs:
                    print(f"    Stable alternatives for {comp_a}-{comp_sym}:")
                    for s1, s2 in stable_pairs:
                        print(f"      {format_nuc(s1)} + {format_nuc(s2)}")
                else:
                    print(f"    No stable alternatives for {comp_a}-{comp_sym}.")

else:
    print("Invalid choice. Defaulting to stable beams only.")

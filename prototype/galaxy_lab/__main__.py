from argparse import ArgumentParser
from pathlib import Path

from .report import build_report, write_report


def main():
    parser = ArgumentParser(description="Generate and check a procedural Milky Way stellar population")
    parser.add_argument("--seed", type=int, default=42, help="Unsigned 64-bit galaxy seed (default 42)")
    parser.add_argument("--radius", type=float, default=100, help="Solar neighbourhood radius in pc")
    parser.add_argument("--trials", type=int, default=128, help="Independent 10-pc census draws")
    parser.add_argument("--output", type=Path, default=Path("reports"), help="Report directory")
    parser.add_argument("--catalogue", type=Path, help="Also export each generated object as CSV")
    args = parser.parse_args()
    if not 0 <= args.seed < 2**64:
        parser.error("--seed must be an unsigned 64-bit integer")
    if not 5 <= args.radius <= 200:
        parser.error("--radius must be between 5 and 200 pc")
    if not 40 <= args.trials <= 4096:
        parser.error("--trials must be between 40 and 4096")
    if args.catalogue and args.catalogue.exists():
        parser.error("--catalogue destination already exists")
    summary, visual = build_report(args.seed, args.radius, args.trials, args.catalogue)
    write_report(summary, visual, args.output)
    print(f"Generated {summary['total']:,} objects within {args.radius:g} pc, seed {args.seed}.")
    if summary["regional_comparison"]:
        comparison = summary["regional_comparison"]
        definition = comparison["comparison"]
        latest = comparison["versions"][-1]
        for region, counts in zip(definition["regions"], latest["regions"]):
            print(f"{region['name']} · {counts['total']:,} objects within {definition['radius_pc']} pc "
                  f"· model {latest['version']} · seed {definition['seed']}")
    if summary["population_20pc"]:
        population = summary["population_20pc"]
        for name, label in (("brown_dwarfs", "Brown dwarfs"), ("low_mass_stars", "Low-mass stars"),
                            ("living_near_solar_mass", "Living near-solar-mass stars")):
            row = population[name]
            lo, hi = row["range"]
            print(f"{label} within 20 pc ({lo:g}–{hi:g} solar masses) · "
                  f"{row['model']:,.0f} model mean · {row['kirkpatrick']:,.0f} census estimate")
    if summary["expanded_population"]:
        wd = summary["expanded_population"]["white_dwarf_shell"]
        lo, hi = wd["mass_range"]
        model = wd["model"]
        census = wd["census"]
        print(f"White dwarfs at 20–40 pc ({lo:g}–{hi:g} solar masses today) · "
              f"{model['in_range'] / model['total']:.1%} simulated · "
              f"{census['in_range'] / census['total']:.1%} census with mass estimates")
    for row in summary["comparison"]:
        if row["percent"]:
            result = f"{row['mean']:.1%} [{row['low']:.1%}, {row['high']:.1%}]"
            observed = f"{row['observed']:.1%}"
        else:
            result = f"{row['mean']:.1f} [{row['low']:.0f}, {row['high']:.0f}]"
            observed = f"{row['observed']:.0f}"
        status = "within" if row["inside"] else "outside"
        print(f"{row['label']} · {result} · observed {observed} ({status} model interval)")
    print(args.output / "stellar-population.html")
    print(args.output / "stellar-population.json")


if __name__ == "__main__":
    main()

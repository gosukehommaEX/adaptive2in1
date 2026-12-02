# Reproduction of published results

One script per published article whose tables or figures are reproduced with
the functions of the package: `reproduce_<Author><Year>.R`. Each script
writes `results/reproduce_<Author><Year>.csv` with one row per published
value (published value, value of the package, difference, verdict PASS,
EXPLAINED, FAIL or INFO). A value that cannot be reproduced is EXPLAINED only
with a reason registered in `../validation/explained.csv`. When the article
reports a simulation, the package value (normal approximation) is compared
with a tolerance of half a unit of the last published digit plus 4 Monte
Carlo standard errors, and the file also gives the standard error and the
tolerance.

# Census data used in Section 6

The four tables are public and are not redistributed here. All are under
`https://www2.census.gov/programs-surveys/`.

| File | Table | Used for |
|---|---|---|
| `demo/tables/families/2022/cps-2022/tabfg3-all.xls` | America's Families and Living Arrangements 2022, Table FG3 | married couples by degree of husband and wife |
| `demo/tables/educational-attainment/2022/cps-detailed-tables/table-2-3.xlsx` | Educational Attainment 2022, Table 2-3 | men aged 25 and over by marital status and education |
| `demo/tables/educational-attainment/2022/cps-detailed-tables/table-2-2.xlsx` | Educational Attainment 2022, Table 2-2 | women, same |
| `acs/summary_file/2022/table-based-SF/data/1YRData/acsdt1y2022-b12501.dat` | ACS 2022 1-year, Table B12501 | women who married in the last year |

The first three come from the Current Population Survey and are in thousands; the ACS count is in persons.

## Conversion

"Graduate" means a bachelor's degree or more.

**Singles.** Never married, divorced and widowed; a second version leaves out the widowed. Graduates are the
sum of the bachelor's, master's, professional and doctoral columns. Non-graduates are the published total
minus graduates. The published categories are rounded to thousands one by one and need not add up to the
total ("Details may not sum to totals due to rounding"), so adding the five lower categories gives slightly
different numbers:

| Thousands | Total | Graduates | Non-graduates, used | Sum of the lower categories |
|---|---|---|---|---|
| Men | 43,074 | 12,512 | 30,562 | 30,562 |
| Men, without widowed | 39,370 | 11,630 | 27,740 | 27,739 |
| Women | 49,253 | 16,089 | 33,164 | 33,162 |
| Women, without widowed | 37,775 | 13,610 | 24,165 | 24,163 |

**Couples.** Table FG3 gives 26,119 graduate husbands, 27,946 graduate wives, 19,673 couples with two
graduates and 28,799 with none. Couples with one graduate are obtained by subtraction: 6,446 with a graduate
husband only and 8,273 with a graduate wife only. Their sum, 14,719, differs from the published 14,720 by
rounding; the four numbers add up to the published total of 63,191. FG3 has no age restriction, while the
tables on singles cover ages 25 and over.

**Separation rate.** In steady state, separations equal marriages: 2,322,727 divided by 63,191 thousand
couples, or .0368 a year.

`python3 -I code/check_census_inputs.py DIR` recomputes these inputs from the four files in DIR and
checks that `certify_application.py`, `certify_marriage.py` and `application_table.py` use the same numbers.

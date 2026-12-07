# Data sources and construction

The estimation sample runs from 1997Q1 through 2026Q1. It contains 117 quarters,
with coverage varying by series. Real zero-coupon yields enter from 1999Q1.
The [replication commands](README.md#reproduce-the-results) use the supplied
data files and require no data downloads or API keys.

## Estimation inputs

- **Yields, macroeconomic series, and survey forecasts.** `macro_data.Rda`
  contains a quarterly dataset with a longer history than the estimation
  sample. The nominal and real zero-coupon curves are quarterly averages of
  Gürkaynak, Sack, and Wright estimates. The short rate, CPI, and real GDP
  series are obtained through FRED. The mean survey forecasts are from the
  Philadelphia Fed. [Data file](Data/macro_data.Rda) · [Yield curves](https://www.federalreserve.gov/data/yield-curve-models.htm) · [FRED](https://fred.stlouisfed.org/) · [Survey of Professional Forecasters](https://www.philadelphiafed.org/surveys-and-data/data-files)
- **Debt stocks and issuance.** `Issuances_and_Schedules_with_TIPS.Rda`
  contains nominal and TIPS debt stocks and issuance flows over 120 quarterly
  maturities. The reconstruction assigns principal and coupon payments from
  Treasury auction records to their payment dates, then discounts those
  payments on the corresponding zero-coupon curves. TIPS cash flows are left
  undiscounted in 1997–98, before the real curve is available. The file
  retains both the promised and market-value schedules. [Data file](Data/Issuances_and_Schedules_with_TIPS.Rda) · [Treasury auction records](https://fiscaldata.treasury.gov/datasets/treasury-securities-auctions-data/treasury-securities-auctions-data)
- **Investor holdings.** `ph_holding_proxies.Rda` contains the four holdings
  proxies used in the model. Sector shares from the Financial Accounts are
  applied to the reconstructed Treasury debt stock. The maturity split uses
  the bill share of sectors with maturity data. The instrument split uses
  the TIPS share in foreign Treasury holdings from the annual TIC surveys.
  The short- and long-maturity proxies have 116 quarterly observations from
  1997Q1 through 2025Q4. The nominal and TIPS proxies have 15 annual
  observations dated in the second quarter of 2011–2025. All four series
  are expressed as shares of nominal GDP. `l210_fred.Rda` preserves the
  sectoral series used to build the proxies and draw the holdings figures.
  [Holdings proxies](Data/processed/ph_holding_proxies.Rda) · [Sectoral inputs](Data/l210_fred.Rda) · [Financial Accounts, Treasury securities (formerly L.210)](https://www.federalreserve.gov/releases/z1/current/html/table_desc_instruments.htm) · [Treasury TIC surveys](https://home.treasury.gov/data/treasury-international-capital-tic-system/us-liabilities-to-foreigners-from-holdings-of-us-securities)

## Comparison series

- **Federal primary balance.** `federal_primary_balance_inputs.csv` contains
  federal net lending or borrowing, interest paid, interest received, and
  nominal GDP. The figure adds net interest payments to net lending and
  sums the resulting primary balance over four quarters. [Data file](Data/processed/federal_primary_balance_inputs.csv) · [Net lending](https://fred.stlouisfed.org/series/AD02RC1Q027SBEA) · [Interest paid](https://fred.stlouisfed.org/series/A091RC1Q027SBEA) · [Interest received](https://fred.stlouisfed.org/series/B094RC1Q027SBEA) · [Nominal GDP](https://fred.stlouisfed.org/series/GDP)
- **Term premia.** `term_premia_quarterly.csv` contains five- and ten-year
  benchmark series in annualized percentage points. The published series
  are quarterly averages of daily estimates. The survey-based series
  combine observed yields with SPF forecasts. [Data file](Data/literature/term_premia_quarterly.csv) · [Adrian–Crump–Moench](https://www.newyorkfed.org/research/data-indicators/term-premia-tabs) · [Kim–Wright](https://www.federalreserve.gov/data/three-factor-nominal-term-structure-model.htm) · [D’Amico–Kim–Wei](https://www.federalreserve.gov/econres/economic-research-data.htm)

## Rebuild the inputs

The macroeconomic and yield inputs are assembled by
[`load_macro_data.R`](Data/load_macro_data.R). The
[auction loader](Scripts/data/build_auctions.R) supplies records to the
[issuance and debt-stock builder](Scripts/data/build_issuance_schedule.R).
The holdings construction combines the
[Financial Accounts builder](Scripts/data/build_z1_holdings_fred.R) and the
[TIC loader](Data/load_foreign_holdings.R) with the reconstructed debt stock
in the [proxy builder](Scripts/data/build_ph_holding_proxies.R).

To rebuild from source, obtain the source files referenced by these scripts,
including the TIC survey tables under `Data/shl/`, and set `FRED_API_KEY` for
FRED downloads. The prepared files preserve the vintages used in the paper.
Later downloads can incorporate revisions. Data and derived inputs remain
subject to the applicable terms of their original providers.

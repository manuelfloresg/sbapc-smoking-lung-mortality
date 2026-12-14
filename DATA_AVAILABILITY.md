# Data availability and scope

Included are aggregate Uruguay smoking survey cells, single-age demographic denominators, processed mortality inputs, source-grouped incidence/mortality totals, reconstruction checks, temporal-split inputs, and fixed synthetic simulation summaries. The analysis files preserve source variable names and cancer-category labels, including Spanish labels where these are data values.

Individual survey microdata, clinical or death records and institutional source workbooks are not distributed. Access to these source materials remains subject to the originating institutions' conditions. The MIT software license does not override third-party data conditions.

Population covers 1950-2070 and supplied ages 0-100. The terminal age category's exact 100+ coverage is not independently established. Incidence source totals cover 2002-2021; endpoint years and ages 85-89 involve documented imputations. Single-age mortality is PCLM-disaggregated and must be distinguished from source-grouped assessment counts. Mortality aggregates retain neighboring-year imputations for 1973 and 2011.

The replication workflow uses the supplied aggregate files directly; source workbooks are not needed to execute it. The scientific provenance and limitations are in `data/metadata/data_provenance.json`. Seed-level simulation files contain synthetic numerical results and no participant records.

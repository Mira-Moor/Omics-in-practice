
import pandas as pd
import numpy as np
import statsmodels.api as sm

data = pd.read_csv(
    "integration_UBTF/Integrated_table_TPM1.tsv",
    sep="\t"
)

# Log-transformed gene expression
y = np.log2(data["mean_TPM"] + 1)

# Binary indicator of detected UBTF binding
data["UBTF_detected"] = (data["UBTF"] > 0).astype(int)

histones = ["H3K27ac", "H3K4me3"]

# Fit regression models with robust standard errors
def fit_model(predictors):
    X = sm.add_constant(data[predictors])
    return sm.OLS(y, X).fit(cov_type="HC3")

m1 = fit_model(histones)
m2 = fit_model(histones + ["UBTF_detected"])
m3 = fit_model(histones + ["UBTF"])
m4 = fit_model(histones + ["UBTF_detected", "UBTF"])

print("Histones only R2:", round(m1.rsquared, 4))
print("Histones + UBTF detection R2:", round(m2.rsquared, 4))
print("Histones + UBTF signal R2:", round(m3.rsquared, 4))
print("Histones + both UBTF variables R2:", round(m4.rsquared, 4))

print("\nAdditional R2 from UBTF detection:",
      round(m2.rsquared - m1.rsquared, 4))

print("Additional R2 from UBTF signal after detection:",
      round(m4.rsquared - m2.rsquared, 4))

print("\nFull model UBTF coefficients and robust p-values:")
for variable in ["UBTF_detected", "UBTF"]:
    print(variable,
          "coefficient:", round(m4.params[variable], 5),
          "p-value:", m4.pvalues[variable])

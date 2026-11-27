import pandas as pd
import numpy as np
import statsmodels.api as sm

# Input and output folder
folder = "integration_UBTF/"

# Read the integrated dataset
data = pd.read_csv(
    folder + "Integrated_table_TPM1.tsv",
    sep="\t"
)

# Calculate log2-transformed gene expression
data["logExpr"] = np.log2(data["mean_TPM"] + 1)

# Define the predictors
predictors = ["UBTF", "H3K27ac", "H3K4me3"]

X = data[predictors]

# Add the intercept to the regression model
X = sm.add_constant(X)

# Define the outcome variable
y = data["logExpr"]

# Fit the multiple linear regression
model = sm.OLS(y, X).fit()

# Display the regression results
print(model.summary())

# Save the complete regression summary
with open(folder + "Multiple_regression_summary.txt", "w") as f:
    f.write(model.summary().as_text())

# Save regression coefficients separately
coefficients = model.summary2().tables[1]

coefficients.to_csv(
    folder + "Regression_coefficients.tsv",
    sep="\t"
)

print("\nMultiple regression completed successfully!")
print("Number of genes:", len(data))
print("R-squared:", round(model.rsquared, 4))

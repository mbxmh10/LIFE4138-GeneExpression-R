import pandas as pd
import numpy as np

# Input dataset containing insect growth measurements
INPUT_CSV = "insect_growth.csv"

# Output file containing data in long format
OUTPUT_LONG = "insect_growth_long.csv"

# Output file containing summarized growth statistics
OUTPUT_SUMMARY = "growth_summary.csv"

# Output file containing calculated percentage growth values
OUTPUT_GROWTH = "percentage_growth.csv"

# Output file containing summarized percentage growth statistics
OUTPUT_GROWTH_SUMMARY = "percentage_growth_summary.csv"

# Output file containing summary statistics in wide format
OUTPUT_WIDE = "growth_summary_wide.csv"

# Output file containing transposed summary table
OUTPUT_TRANSPOSED = "growth_summary_transposed.csv"

# Experimental treatment groups
TREATMENTS = ["Low", "Moderate", "High"]

# Days on which insect growth was measured
MEASUREMENT_DAYS = [0, 7, 14, 21]

# Load and validate insect growth dataset

def load_data(filename):

    df = pd.read_csv(filename)

    required_columns = [
        "individual",
        "treatment",
        "mass_day0",
        "mass_day7",
        "mass_day14",
        "mass_day21"
    ]

    missing = list(
        set(required_columns) - set(df.columns)
    )

    if len(missing) > 0:
        raise ValueError(
            "Missing required columns: "
            + ", ".join(missing)
        )

    if df["individual"].duplicated().any():
        raise ValueError(
            "Duplicate individual identifiers found"
        )

    mass_columns = [
        "mass_day0",
        "mass_day7",
        "mass_day14",
        "mass_day21"
    ]

    for col in mass_columns:
        if not pd.api.types.is_numeric_dtype(df[col]):
            raise ValueError(
                "Body mass columns must contain numeric values"
            )

    # Error identified:
    # Percentage growth calculation divides by mass_day0.
    # Zero or negative baseline masses would cause invalid
    # percentage growth values.

    # Correction:
    # Ensure baseline masses are greater than zero.
    if (df["mass_day0"] <= 0).any():
        raise ValueError(
            "Baseline masses must be greater than zero"
        )

    return df

# Convert data from wide format to long format

def reshape_data(df):

    long_data = pd.melt(
        df,
        id_vars=["individual", "treatment"],
        value_vars=[
            "mass_day0",
            "mass_day7",
            "mass_day14",
            "mass_day21"
        ],
        var_name="day",
        value_name="mass"
    )

    long_data["day"] = (
        long_data["day"]
        .str.replace("mass_day", "", regex=False)
        .astype(int)
    )

    return long_data

# Data cleaning

def clean_data(df):

    df = df[
        df["treatment"].isin(TREATMENTS)
    ]

    df = df[
        df["day"].isin(MEASUREMENT_DAYS)
    ]

    df = df[
        df["mass"].notna()
    ]

    df = df[
        df["mass"] > 0
    ]

    df = df.sort_values(
        by=["treatment", "individual", "day"]
    )

    return df

# Calculate summary statistics for each treatment group and day

def calculate_summary(df):

    summary = (
        df.groupby(
            ["treatment", "day"]
        )
        .agg(
            mean_mass=("mass", "mean"),
            sd_mass=("mass", "std"),
            n=("mass", "count")
        )
        .reset_index()
    )

    summary["sem"] = (
        summary["sd_mass"]
        / np.sqrt(summary["n"])
    )

    summary = summary.sort_values(
        ["treatment", "day"]
    )

    return summary

# Calculate percentage growth

def calculate_growth(df):

    growth_data = (
        df[df["day"].isin([0, 21])]
        .pivot(
            index=["individual", "treatment"],
            columns="day",
            values="mass"
        )
        .reset_index()
    )

    growth_data.columns = [
        "individual",
        "treatment",
        "day0",
        "day21"
    ]

    growth_data = growth_data.dropna(
        subset=["day0", "day21"]
    )

    growth_data["percentage_growth"] = (
        (
            growth_data["day21"]
            - growth_data["day0"]
        )
        / growth_data["day0"]
    ) * 100

    growth_data = growth_data.sort_values(
        ["treatment", "individual"]
    )

    return growth_data

# Calculate summary statistics for percentage growth

def summarise_growth(df):

    growth_summary = (
        df.groupby("treatment")
        .agg(
            mean_growth=("percentage_growth", "mean"),
            sd_growth=("percentage_growth", "std"),
            n=("percentage_growth", "count")
        )
        .reset_index()
    )

    growth_summary["sem"] = (
        growth_summary["sd_growth"]
        / np.sqrt(growth_summary["n"])
    )

    return growth_summary

# Create alternative summary table formats

def reshape_summary(summary):

    mean_data = summary[
        ["treatment", "day", "mean_mass"]
    ]

    wide_summary = (
        mean_data.pivot(
            index="day",
            columns="treatment",
            values="mean_mass"
        )
        .reset_index()
    )

    mass_matrix = wide_summary[
        TREATMENTS
    ].to_numpy()

    transposed = pd.DataFrame(
        mass_matrix.T,
        columns=[
            f"day{d}"
            for d in wide_summary["day"]
        ]
    )

    transposed.insert(
        0,
        "treatment",
        TREATMENTS
    )

    return {
        "wide": wide_summary,
        "transposed": transposed
    }

# Export results

def export_results(
    long_data,
    summary,
    growth_data,
    growth_summary,
    reshaped
):

    long_data.to_csv(
        OUTPUT_LONG,
        index=False
    )

    summary.to_csv(
        OUTPUT_SUMMARY,
        index=False
    )

    growth_data.to_csv(
        OUTPUT_GROWTH,
        index=False
    )

    growth_summary.to_csv(
        OUTPUT_GROWTH_SUMMARY,
        index=False
    )

    reshaped["wide"].to_csv(
        OUTPUT_WIDE,
        index=False
    )

    reshaped["transposed"].to_csv(
        OUTPUT_TRANSPOSED,
        index=False
    )

    print(
        "All results exported successfully."
    )

# Load and validate dataset
df = load_data(INPUT_CSV)

# Convert data to long format
long_data = reshape_data(df)

# Clean and filter dataset
long_data = clean_data(long_data)

# Calculate body mass summary statistics
summary = calculate_summary(long_data)

# Calculate percentage growth for each individual
growth_data = calculate_growth(long_data)

# Summarise percentage growth by treatment
growth_summary = summarise_growth(growth_data)

# Create alternative summary table formats
reshaped = reshape_summary(summary)

# Error identified:
# Results were never exported because
# export_results() was defined but never called.

# Correction:
# Call export_results() so that all required
# CSV files are created.
export_results(
    long_data,
    summary,
    growth_data,
    growth_summary,
    reshaped
)

# Display body mass summary
print("\nBody mass summary:\n")
print(summary)

# Display percentage growth summary
print("\nPercentage growth summary:\n")
print(growth_summary)
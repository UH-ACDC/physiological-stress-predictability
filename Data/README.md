# STREL II

STREL II is an expanded version of the naturalistic Stress and Relaxation (STREL) dataset accompanying the article *Temporal Predictability of Physiological Stress in Everyday Life* by **Faustina Mley Nartey, Corinna Rott, and Ioannis Pavlidis**.

The study was conducted by Maastricht University, with the study protocol designed and the data collected by Corinna Rott. The accompanying computational analyses were developed at the **Affective & Data Computing Lab (ACDC), Department of Computer Science, University of Houston**, Houston, TX, USA.

## Dataset overview

STREL II comprises longitudinal physiological and contextual observations from 47 participants: 14 emergency-care leaders and 33 special-police leaders. Participants were monitored for up to four days, representing two standard working days (WD1 and WD2), a critical working day (CD), and a non-working day (ND).

The distributed analysis dataset contains 34,310 records and 23 variables. It is a column subset of the broader STREL II study dataset and includes all variables required by the accompanying analyses, plus gender and profession for verifying the cohort description. No records, retained values, or temporal fields were changed. Of these records, 22,202 five-minute epochs meet the eligibility criteria for the physiological stress analysis reported in the accompanying article.

## Files

- `STREL-II.csv` — Analysis dataset.
- `Data-Dictionary.csv` — Variable descriptions, units, coding conventions, and analytical usage.
- `SHA256SUMS.txt` — SHA-256 checksum for dataset integrity verification.

## Temporal conventions

The `Date` field is used for study-date grouping and day-boundary checks, whereas the `Time` field is used for chronological ordering and exact five-minute temporal matching. For some records, the supplied `Date` differs from the calendar date encoded in `Time`.

The timestamps contain no explicit time-zone offset. Script 01 reads the clock strings explicitly for Figure 1 using `America/Chicago`; script 02 retains the original `data.table::fread()` timestamp import followed by `as.POSIXct()`. These are computational conventions, not geographical time-zone assignments.

For numerical reproducibility, the dataset should be used as distributed, preserving its temporal fields and row order.

## Heart rate normalization

The participant-specific heart rate reference is calculated as the arithmetic mean of one finite daily baseline heart rate assessment per participant and supplied study date, across available assessment days. Normalized heart rate is computed by subtracting this reference from the heart rate of each epoch.

## Responsible use

STREL II contains pseudonymized longitudinal physiological, behavioral, occupational, demographic, and questionnaire data. Users should respect participant privacy and refrain from attempts at reidentification.

Please cite the accompanying article and the [original STREL publication](https://doi.org/10.1109/TAFFC.2025.3616270) when using the dataset.

**Corresponding author:** Ioannis Pavlidis ([ipavlidis@uh.edu](mailto:ipavlidis@uh.edu))

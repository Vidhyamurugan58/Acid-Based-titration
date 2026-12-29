/*
     PROJECT : ACID-BASE TITRATION LAB ASSISTANT
     COURSE : C PROGRAMMING
     LANGUAGE: C (C11)

     Features:
     1. Burette reading and concordant titre analysis
     2. Normality, molarity and strength calculations
     3. Concentrated stock solution dilution calculator
     4. Strong acid-strong base pH simulation
     5. Experiment record storage, display, search and delete
     6. Binary file saving and text audit report
*/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <ctype.h>
#include <time.h>

#define MAX_TRIALS 20
#define MAX_RECORDS 100
#define MAX_NAME 60
#define MAX_ID 20
#define TOLERANCE 0.10
#define BURETTE_LIMIT 50.0
#define DATABASE_FILE "titration_db.bin"
#define REPORT_FILE "titration_audit_report.txt"

typedef struct
{
    int trialNumber;
    double initialReading;
    double finalReading;
    double titreVolume;
    int concordant;
} Trial;

typedef struct
{
    char id[MAX_ID];
    char analyst[MAX_NAME];
    char date[20];
    char analyte[MAX_NAME];
    char titrant[MAX_NAME];
    char indicator[MAX_NAME];

    double molecularWeight;
    int analyteNFactor;
    int titrantNFactor;
    double analyteVolume;

    int trialCount;
    Trial trials[MAX_TRIALS];

    int concordantCount;
    double meanTitre;
    double titrantNormality;
    double analyteNormality;
    double analyteMolarity;
    double strength;
    double referenceNormality;
    double percentageError;
    int auditStatus;
} Experiment;

Experiment records[MAX_RECORDS];
int recordCount = 0;
int calculationCount = 0;

/* Function declarations */
void displayBanner(void);
void displayMenu(void);
void clearInput(void);
void readString(const char *message, char *value, int size);
double readDouble(const char *message, double minimum, double maximum);
int readInteger(const char *message, int minimum, int maximum);
void getDate(char *buffer, size_t size);
void calculateTitration(Experiment *exp);
void createExperiment(void);
void displayExperiment(const Experiment *exp);
void displayAllExperiments(void);
void searchExperiment(void);
void deleteExperiment(void);
void saveDatabase(void);
void loadDatabase(void);
void exportReport(void);
void dilutionCalculator(void);
double calculatePH(int mode, double ca, double va,
                   double cb, double vb);
void simulatePHCurve(void);
double targetVolumeSolver(int mode, double ca, double va,
                          double cb, double target,
                          double low, double high, int depth);
void indicatorReference(void);
void pauseScreen(void);

/* Remove remaining characters from the input line */
void clearInput(void)
{
    int ch;
    while ((ch = getchar()) != '\n' && ch != EOF)
        ;
}

/* Read a text value safely */
void readString(const char *message, char *value, int size)
{
    printf("%s", message);

    if (fgets(value, size, stdin) == NULL)
    {
        value[0] = '\0';
        return;
    }

    value[strcspn(value, "\n")] = '\0';

    if (value[0] == '\0')
        strcpy(value, "Not specified");
}

/* Read a valid decimal number */
double readDouble(const char *message, double minimum, double maximum)
{
    double value;
    int valid;

    while (1)
    {
        printf("%s", message);
        valid = scanf("%lf", &value);

        if (valid == 1 && value >= minimum && value <= maximum)
        {
            clearInput();
            return value;
        }

        printf("Invalid input. Enter a value from %.3f to %.3f.\n",
               minimum, maximum);
        clearInput();
    }
}

/* Read a valid integer */
int readInteger(const char *message, int minimum, int maximum)
{
    int value;
    int valid;

    while (1)
    {
        printf("%s", message);
        valid = scanf("%d", &value);

        if (valid == 1 && value >= minimum && value <= maximum)
        {
            clearInput();
            return value;
        }

        printf("Invalid input. Enter an integer from %d to %d.\n",
               minimum, maximum);
        clearInput();
    }
}

/* Get current system date */
void getDate(char *buffer, size_t size)
{
    time_t now = time(NULL);
    struct tm *current = localtime(&now);

    if (current != NULL)
        strftime(buffer, size, "%d-%m-%Y", current);
    else
        snprintf(buffer, size, "Date unavailable");
}

/* Display application heading */
void displayBanner(void)
{
    printf("\n====================================================\n");
    printf("       ACID-BASE TITRATION LAB ASSISTANT\n");
    printf("             MOLARITY CALCULATOR\n");
    printf("====================================================\n");
}

/* Display main menu */
void displayMenu(void)
{
    printf("\n-------------------- MAIN MENU --------------------\n");
    printf("1. New titration experiment\n");
    printf("2. Stock solution dilution calculator\n");
    printf("3. Strong acid-strong base pH simulator\n");
    printf("4. Display all experiment records\n");
    printf("5. Search experiment by ID\n");
    printf("6. Delete experiment record\n");
    printf("7. Export laboratory audit report\n");
    printf("8. Save database\n");
    printf("9. Exit\n");
    printf("---------------------------------------------------\n");
}

/* Identify concordant titre readings and calculate results */
void calculateTitration(Experiment *exp)
{
    int i, j;
    double sum = 0.0;

    exp->concordantCount = 0;

    for (i = 0; i < exp->trialCount; i++)
        exp->trials[i].concordant = 0;

    for (i = 0; i < exp->trialCount; i++)
    {
        for (j = i + 1; j < exp->trialCount; j++)
        {
            double difference =
                fabs(exp->trials[i].titreVolume -
                     exp->trials[j].titreVolume);

            if (difference <= TOLERANCE)
            {
                exp->trials[i].concordant = 1;
                exp->trials[j].concordant = 1;
            }
        }
    }

    for (i = 0; i < exp->trialCount; i++)
    {
        if (exp->trials[i].concordant)
        {
            sum += exp->trials[i].titreVolume;
            exp->concordantCount++;
        }
    }

    if (exp->concordantCount >= 2)
    {
        exp->meanTitre = sum / exp->concordantCount;
    }
    else
    {
        sum = 0.0;

        for (i = 0; i < exp->trialCount; i++)
            sum += exp->trials[i].titreVolume;

        exp->meanTitre = sum / exp->trialCount;
    }

    /*
        N1V1 = N2V2

        Analyte normality =
        Titrant normality * Mean titre / Analyte volume
    */

    exp->analyteNormality =
        (exp->titrantNormality * exp->meanTitre) /
        exp->analyteVolume;

    exp->analyteMolarity =
        exp->analyteNormality / exp->analyteNFactor;

    exp->strength =
        exp->analyteMolarity * exp->molecularWeight;

    if (exp->referenceNormality > 0.0)
    {
        exp->percentageError =
            fabs(exp->analyteNormality - exp->referenceNormality) /
            exp->referenceNormality * 100.0;

        exp->auditStatus =
            (exp->percentageError <= 1.0) ? 1 : 0;
    }
    else
    {
        exp->percentageError = 0.0;
        exp->auditStatus = -1;
    }
}

/* Print a complete experiment report */
void displayExperiment(const Experiment *exp)
{
    int i;

    printf("\n====================================================\n");
    printf("              TITRATION ANALYSIS REPORT\n");
    printf("====================================================\n");
    printf("Experiment ID        : %s\n", exp->id);
    printf("Analyst              : %s\n", exp->analyst);
    printf("Date                 : %s\n", exp->date);
    printf("Analyte              : %s\n", exp->analyte);
    printf("Titrant              : %s\n", exp->titrant);
    printf("Indicator            : %s\n", exp->indicator);
    printf("Analyte volume       : %.2f mL\n", exp->analyteVolume);
    printf("Molecular weight     : %.3f g/mol\n", exp->molecularWeight);
    printf("Analyte n-factor     : %d\n", exp->analyteNFactor);
    printf("Titrant normality    : %.4f N\n", exp->titrantNormality);

    printf("\nBURETTE READINGS\n");
    printf("Trial Initial    Final    Titre     Status\n");

    for (i = 0; i < exp->trialCount; i++)
    {
        printf("%-6d %-8.2f %-8.2f %-9.2f %s\n",
               exp->trials[i].trialNumber,
               exp->trials[i].initialReading,
               exp->trials[i].finalReading,
               exp->trials[i].titreVolume,
               exp->trials[i].concordant ? "Concordant" : "Rough");
    }

    printf("\nConcordant readings : %d\n", exp->concordantCount);
    printf("Mean titre volume   : %.3f mL\n", exp->meanTitre);
    printf("Analyte normality   : %.4f N\n", exp->analyteNormality);
    printf("Analyte molarity    : %.4f M\n", exp->analyteMolarity);
    printf("Strength            : %.4f g/L\n", exp->strength);

    if (exp->auditStatus >= 0)
    {
        printf("Percentage error    : %.2f%%\n", exp->percentageError);
        printf("Accuracy status     : %s\n",
               exp->auditStatus ? "PASS" : "FAIL");
    }
    else
    {
        printf("Accuracy status     : Not provided\n");
    }

    printf("====================================================\n");
}

/* Enter a new experiment and calculate its results */
void createExperiment(void)
{
    Experiment exp;
    int i;

    if (recordCount >= MAX_RECORDS)
    {
        printf("Database is full. Delete a record before adding another.\n");
        return;
    }

    memset(&exp, 0, sizeof(exp));

    printf("\nNEW TITRATION EXPERIMENT\n");

    readString("Experiment ID: ", exp.id, sizeof(exp.id));
    readString("Analyst name: ", exp.analyst, sizeof(exp.analyst));
    readString("Analyte name/formula: ", exp.analyte, sizeof(exp.analyte));
    readString("Titrant name/formula: ", exp.titrant, sizeof(exp.titrant));
    readString("Indicator used: ", exp.indicator, sizeof(exp.indicator));

    getDate(exp.date, sizeof(exp.date));

    exp.molecularWeight =
        readDouble("Analyte molecular weight (g/mol): ", 0.001, 10000.0);

    exp.analyteNFactor =
        readInteger("Analyte n-factor: ", 1, 10);

    exp.titrantNFactor =
        readInteger("Titrant n-factor: ", 1, 10);

    exp.analyteVolume =
        readDouble("Pipetted analyte volume (mL): ", 0.01, 1000.0);

    exp.titrantNormality =
        readDouble("Standard titrant normality (N): ", 0.000001, 100.0);

    exp.trialCount =
        readInteger("Number of trials (2-20): ", 2, MAX_TRIALS);

    for (i = 0; i < exp.trialCount; i++)
    {
        printf("\nTrial %d\n", i + 1);

        exp.trials[i].trialNumber = i + 1;

        exp.trials[i].initialReading =
            readDouble("Initial burette reading (mL): ",
                       0.0, BURETTE_LIMIT);

        exp.trials[i].finalReading =
            readDouble("Final burette reading (mL): ",
                       0.0, BURETTE_LIMIT);

        while (exp.trials[i].finalReading <=
               exp.trials[i].initialReading)
        {
            printf("Final reading must be greater than initial reading.\n");

            exp.trials[i].finalReading =
                readDouble("Enter final reading again (mL): ",
                           0.0, BURETTE_LIMIT);
        }

        exp.trials[i].titreVolume =
            exp.trials[i].finalReading -
            exp.trials[i].initialReading;
    }

    exp.referenceNormality =
        readDouble("Reference normality (0 if unknown): ",
                   0.0, 100.0);

    calculateTitration(&exp);
    records[recordCount] = exp;
    recordCount++;
    calculationCount++;

    displayExperiment(&exp);
    printf("Experiment successfully added.\n");
}

/* Display a short list of all stored experiments */
void displayAllExperiments(void)
{
    int i;

    if (recordCount == 0)
    {
        printf("\nNo experiment records available.\n");
        return;
    }

    printf("\n%-5s %-15s %-18s %-12s %-12s\n",
           "No.", "ID", "Analyte", "Mean titre", "Normality");

    for (i = 0; i < recordCount; i++)
    {
        printf("%-5d %-15s %-18s %-12.3f %-12.4f\n",
               i + 1,
               records[i].id,
               records[i].analyte,
               records[i].meanTitre,
               records[i].analyteNormality);
    }
}

/* Search for a record using its experiment ID */
void searchExperiment(void)
{
    char searchID[MAX_ID];
    int i;

    readString("Enter experiment ID to search: ",
               searchID, sizeof(searchID));

    for (i = 0; i < recordCount; i++)
    {
        if (strcmp(records[i].id, searchID) == 0)
        {
            displayExperiment(&records[i]);
            return;
        }
    }

    printf("Experiment ID not found.\n");
}

/* Delete an experiment from the database */
void deleteExperiment(void)
{
    char searchID[MAX_ID];
    int i, j;

    if (recordCount == 0)
    {
        printf("No records to delete.\n");
        return;
    }

    readString("Enter experiment ID to delete: ",
               searchID, sizeof(searchID));

    for (i = 0; i < recordCount; i++)
    {
        if (strcmp(records[i].id, searchID) == 0)
        {
            for (j = i; j < recordCount - 1; j++)
                records[j] = records[j + 1];

            recordCount--;
            printf("Experiment record deleted successfully.\n");
            return;
        }
    }

    printf("Experiment ID not found.\n");
}

/* Save experiment records in a binary file */
void saveDatabase(void)
{
    FILE *file = fopen(DATABASE_FILE, "wb");

    if (file == NULL)
    {
        printf("Unable to save database file.\n");
        return;
    }

    fwrite(&recordCount, sizeof(int), 1, file);
    fwrite(records, sizeof(Experiment), recordCount, file);

    fclose(file);
    printf("Database saved successfully.\n");
}

/* Load previously saved experiment records */
void loadDatabase(void)
{
    FILE *file = fopen(DATABASE_FILE, "rb");
    int savedCount;

    if (file == NULL)
        return;

    if (fread(&savedCount, sizeof(int), 1, file) != 1 ||
        savedCount < 0 || savedCount > MAX_RECORDS)
    {
        fclose(file);
        printf("Database file is invalid.\n");
        return;
    }

    if (fread(records, sizeof(Experiment), savedCount, file)
        != (size_t)savedCount)
    {
        fclose(file);
        printf("Database could not be read completely.\n");
        return;
    }

    recordCount = savedCount;
    fclose(file);

    printf("%d experiment record(s) loaded.\n", recordCount);
}

/* Export stored records as a readable text report */
void exportReport(void)
{
    FILE *file;
    int i, j;

    file = fopen(REPORT_FILE, "w");

    if (file == NULL)
    {
        printf("Unable to create audit report.\n");
        return;
    }

    fprintf(file, "ACID-BASE TITRATION LAB AUDIT REPORT\n");
    fprintf(file, "===================================\n\n");
    fprintf(file, "Total experiments: %d\n\n", recordCount);

    for (i = 0; i < recordCount; i++)
    {
        Experiment *exp = &records[i];

        fprintf(file, "Experiment ID: %s\n", exp->id);
        fprintf(file, "Analyst: %s\n", exp->analyst);
        fprintf(file, "Date: %s\n", exp->date);
        fprintf(file, "Analyte: %s\n", exp->analyte);
        fprintf(file, "Titrant: %s\n", exp->titrant);

        fprintf(file, "Trial readings:\n");

        for (j = 0; j < exp->trialCount; j++)
        {
            fprintf(file, "Trial %d: Initial %.2f mL, Final %.2f mL, "
                          "Titre %.2f mL\n",
                    exp->trials[j].trialNumber,
                    exp->trials[j].initialReading,
                    exp->trials[j].finalReading,
                    exp->trials[j].titreVolume);
        }

        fprintf(file, "Mean titre: %.3f mL\n", exp->meanTitre);
        fprintf(file, "Normality: %.4f N\n", exp->analyteNormality);
        fprintf(file, "Molarity: %.4f M\n", exp->analyteMolarity);
        fprintf(file, "Strength: %.4f g/L\n", exp->strength);

        if (exp->auditStatus >= 0)
            fprintf(file, "Percentage error: %.2f%%\n",
                    exp->percentageError);

        fprintf(file, "-----------------------------------\n\n");
    }

    fclose(file);
    printf("Audit report exported to %s\n", REPORT_FILE);
}

/* Calculate stock solution concentration and dilution volume */
void dilutionCalculator(void)
{
    double purity, density, molecularWeight;
    double nFactor, targetVolume, targetMolarity;
    double stockMolarity, stockVolume, waterVolume;

    printf("\nSTOCK SOLUTION DILUTION CALCULATOR\n");

    purity = readDouble("Purity (% w/w): ", 0.01, 100.0);
    density = readDouble("Density (g/mL): ", 0.001, 5.0);
    molecularWeight =
        readDouble("Molecular weight (g/mol): ", 0.001, 10000.0);
    nFactor = readDouble("n-factor: ", 1.0, 10.0);

    /*
         Stock molarity = density * 1000 * purity fraction / MW
         C1V1 = C2V2
    */

    stockMolarity =
        density * 1000.0 * (purity / 100.0) / molecularWeight;

    printf("Stock molarity: %.4f M\n", stockMolarity);
    printf("Stock normality: %.4f N\n", stockMolarity * nFactor);

    targetVolume =
        readDouble("Target solution volume (mL): ", 0.1, 10000.0);

    targetMolarity =
        readDouble("Target molarity (M): ", 0.000001, stockMolarity);

    if (targetMolarity > stockMolarity)
    {
        printf("Target concentration cannot exceed stock concentration.\n");
        return;
    }

    stockVolume =
        (targetMolarity * targetVolume) / stockMolarity;

    waterVolume = targetVolume - stockVolume;

    printf("\nDILUTION RESULT\n");
    printf("Stock solution required: %.3f mL\n", stockVolume);
    printf("Approximate water volume: %.3f mL\n", waterVolume);
    printf("Add stock to water and make up to the final mark.\n");
    printf("For acids, always add acid to water, never water to acid.\n");
}

/* Calculate pH for strong acid-strong base titration.
   mode 1: acid in flask, base in burette
   mode 2: base in flask, acid in burette
*/
double calculatePH(int mode, double ca, double va,
                   double cb, double vb)
{
    double acidMoles, baseMoles, totalVolume;
    double excess;

    acidMoles = ca * va / 1000.0;
    baseMoles = cb * vb / 1000.0;
    totalVolume = (va + vb) / 1000.0;

    if (totalVolume <= 0.0)
        return 7.0;

    if (mode == 1)
    {
        excess = acidMoles - baseMoles;

        if (fabs(excess) < 1.0e-12)
            return 7.0;

        if (excess > 0.0)
        {
            double hydrogen = excess / totalVolume;
            return -log10(hydrogen);
        }
        else
        {
            double hydroxide = (-excess) / totalVolume;
            return 14.0 + log10(hydroxide);
        }
    }
    else
    {
        excess = baseMoles - acidMoles;

        if (fabs(excess) < 1.0e-12)
            return 7.0;

        if (excess > 0.0)
        {
            double hydroxide = excess / totalVolume;
            return 14.0 + log10(hydroxide);
        }
        else
        {
            double hydrogen = (-excess) / totalVolume;
            return -log10(hydrogen);
        }
    }
}

/* Recursive bisection method to find volume for a target pH */
double targetVolumeSolver(int mode, double ca, double va,
                          double cb, double target,
                          double low, double high, int depth)
{
    double middle, calculated;

    if (depth <= 0 || high - low < 0.0001)
        return (low + high) / 2.0;

    middle = (low + high) / 2.0;
    calculated = calculatePH(mode, ca, va, cb, middle);

    if (mode == 1)
    {
        if (calculated < target)
            return targetVolumeSolver(mode, ca, va, cb, target,
                                      middle, high, depth - 1);

        return targetVolumeSolver(mode, ca, va, cb, target,
                                  low, middle, depth - 1);
    }
    else
    {
        if (calculated > target)
            return targetVolumeSolver(mode, ca, va, cb, target,
                                      middle, high, depth - 1);

        return targetVolumeSolver(mode, ca, va, cb, target,
                                  low, middle, depth - 1);
    }
}

/* Display a simulated pH curve */
void simulatePHCurve(void)
{
    int mode, i;
    double ca, va, cb, veq, vb, ph;
    double target, result;

    printf("\nSTRONG ACID-STRONG BASE pH SIMULATOR\n");
    printf("1. Acid in flask, base in burette\n");
    printf("2. Base in flask, acid in burette\n");

    mode = readInteger("Select titration mode: ", 1, 2);
    ca = readDouble("Flask concentration (M): ", 0.000001, 10.0);
    va = readDouble("Flask volume (mL): ", 0.01, 1000.0);
    cb = readDouble("Burette concentration (M): ", 0.000001, 10.0);

    veq = (ca * va) / cb;
    printf("\nEquivalence volume: %.3f mL\n", veq);

    printf("\nVolume (mL)         pH       Region\n");

    for (i = 0; i <= 20; i++)
    {
        vb = (2.0 * veq * i) / 20.0;
        ph = calculatePH(mode, ca, va, cb, vb);

        if (fabs(vb - veq) < 0.0001)
            printf("%-16.3f %-8.2f Equivalence\n", vb, ph);
        else if ((mode == 1 && vb < veq) ||
                 (mode == 2 && vb > veq))
            printf("%-16.3f %-8.2f Before equivalence\n", vb, ph);
        else
            printf("%-16.3f %-8.2f After equivalence\n", vb, ph);
    }

    target = readDouble("\nEnter target pH (0-14): ", 0.0, 14.0);

    result = targetVolumeSolver(mode, ca, va, cb,
                                target, 0.0, 2.0 * veq, 60);

    printf("Approximate titrant volume for target pH %.2f: %.4f mL\n",
           target, result);
}

/* Print common indicator pH ranges */
void indicatorReference(void)
{
    printf("\nINDICATOR REFERENCE\n");
    printf("-----------------------------------------------\n");
    printf("Indicator          pH range       Colour change\n");
    printf("-----------------------------------------------\n");
    printf("Methyl orange      3.1 - 4.4      Red to yellow\n");
    printf("Methyl red         4.4 - 6.2      Red to yellow\n");
    printf("Bromothymol blue   6.0 - 7.6      Yellow to blue\n");
    printf("Phenolphthalein    8.2 - 10.0     Colourless to pink\n");
    printf("-----------------------------------------------\n");
}

/* Wait for the user before returning to menu */
void pauseScreen(void)
{
    printf("\nPress Enter to continue...");
    getchar();
}

/* Main function */
int main(void)
{
    int choice;

    loadDatabase();

    while (1)
    {
        displayBanner();
        displayMenu();

        choice = readInteger("Enter your choice (1-9): ", 1, 9);

        switch (choice)
        {
            case 1:
                createExperiment();
                break;

            case 2:
                dilutionCalculator();
                break;

            case 3:
                simulatePHCurve();
                indicatorReference();
                break;

            case 4:
                displayAllExperiments();
                break;

            case 5:
                searchExperiment();
                break;

            case 6:
                deleteExperiment();
                break;

            case 7:
                exportReport();
                break;

            case 8:
                saveDatabase();
                break;

            case 9:
                saveDatabase();
                printf("\nTotal calculations this session: %d\n",
                       calculationCount);
                printf("Thank you for using the Titration Lab Assistant.\n");
                return 0;
        }

        pauseScreen();
    }
}

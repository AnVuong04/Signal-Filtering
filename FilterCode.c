#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#define MAX_SIZE 2048

// Function Prototypes
double* convolution(double x[], double h[], int lenOfX, int lenOfH, int* lenOfCon);
double difference_equation(double B[], double x[], int n, int M);
void dft(double *seq, double *real, double *imag, int N);
void dft_filter(double *input, double *filter, double *output, int N);
void magnitude(double *real, double *imag, double *mag, int N);
int get_seq(const char *filename, double *seq);
void upload_csv(const char *filename, double *data, int N, const char *header);

int main() {
    double input[MAX_SIZE], filter[MAX_SIZE];
    int inputLen = get_seq("input.csv", input);
    int filterLen = get_seq("filter.csv", filter);

    if (inputLen <= 0 || filterLen <= 0) {
        fprintf(stderr, "Error: input.\n");
        return 1;
    }

    //convolution
    int convLen;
    double *convolution_result = convolution((double*)input, (double*)filter, inputLen, filterLen, &convLen);
    upload_csv("convolutionOutput.csv", (double*)convolution_result, convLen, "Sample,Convolution Output");
    printf("Convolution: Finished\n");

    //difference equation
    double diff_output[MAX_SIZE] = {0};
    for (int n = 0; n < inputLen; n++) {
        diff_output[n] = difference_equation(filter, input, n, filterLen - 1);
    }
    upload_csv("DifferenceEquationOutput.csv", diff_output, inputLen, "Sample,Difference Equation Output");
    printf("Difference equation: Finished\n");

    //DFT
    double dft_output[MAX_SIZE] = {0};
    dft_filter(input, filter, dft_output, inputLen);
    upload_csv("DFTOutput.csv", dft_output, inputLen, "Sample,DFT Output");
    printf("DFT: Finished\n");

    free(convolution_result);

    return 0;
}

//convolution
double* convolution(double x[], double h[], int lenOfX, int lenOfH, int* lenOfCon) {
    *lenOfCon = lenOfX + lenOfH - 1;
    double *c = (double*) calloc(*lenOfCon, sizeof(double));

    for (int i = 0; i < lenOfX; i++) {
        for (int j = (lenOfH - 1); j >= 0; j--) {
            c[i + j] += x[i] * h[j];
        }
    }

    return c;
}

//difference equation
double difference_equation(double B[], double x[], int n, int M) {
    double y_n = 0.0;

    for (int r = 0; r <= M; r++) {
        if (n - r >= 0) {
            y_n += B[r] * x[n - r];
        }
    }

    return y_n;
}

//filtering with DFT
void dft_filter(double *input, double *filter, double *output, int N) {
    double realInput[MAX_SIZE] = {0}, imagInput[MAX_SIZE] = {0};
    double realFilter[MAX_SIZE] = {0}, imagFilter[MAX_SIZE] = {0};
    double realOutput[MAX_SIZE] = {0}, imagOutput[MAX_SIZE] = {0};
    double magnitudeOutput[MAX_SIZE] = {0};

    dft(input, realInput, imagInput, N);
    dft(filter, realFilter, imagFilter, N);

    for (int k = 0; k < N; k++) {
        realOutput[k] = realInput[k] * realFilter[k] - imagInput[k] * imagFilter[k];
        imagOutput[k] = realInput[k] * imagFilter[k] + imagInput[k] * realFilter[k];
    }

    magnitude(realOutput, imagOutput, magnitudeOutput, N);

    upload_csv("DFTFreqOutput.csv", magnitudeOutput, N, "Frequency,Magnitude");

    //inverse DFT
    idft(realOutput, imagOutput, output, N);
}

//inverse dft
void idft(double *real, double *imag, double *output, int N) {
    for (int n = 0; n < N; n++) {
        output[n] = 0.0;
        for (int k = 0; k < N; k++) {
            double angle = 2 * M_PI * k * n / N;
            output[n] += real[k] * cos(angle) - imag[k] * sin(angle);
        }
        output[n] /= N;
    }
}

//DFT
void dft(double *seq, double *real, double *imag, int N) {
    for (int k = 0; k < N; k++) {
        real[k] = 0;
        imag[k] = 0;
        for (int n = 0; n < N; n++) {
            double angle = -2 * M_PI * k * n / N;
            real[k] += seq[n] * cos(angle);
            imag[k] += seq[n] * sin(angle);
        }
    }
}

//magnitude
void magnitude(double *real, double *imag, double *mag, int N) {
    for (int i = 0; i < N; i++) {
        mag[i] = sqrt(real[i] * real[i] + imag[i] * imag[i]);
    }
}

//sequence from csv
int get_seq(const char *filename, double *seq) {
    FILE *file = fopen(filename, "r");
    if (!file) {
        perror("Error: opening file");
        return -1;
    }

    int count = 0;
    while (fscanf(file, "%lf,", &seq[count]) != EOF && count < MAX_SIZE) {
        count++;
    }

    fclose(file);
    return count;
}

//data to csv
void upload_csv(const char *filename, double *data, int N, const char *header) {
    FILE *file = fopen(filename, "w");
    if (!file) {
        perror("Error: opening file");
        return;
    }

    for (int i = 0; i < N; i++) {
        fprintf(file, "%d,%f\n", i, data[i]);
    }

    fclose(file);
}

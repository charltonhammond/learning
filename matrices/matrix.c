/*
 * Compile with: gcc -O3 -mavx2 -mfma -fopenmp matrix.c -o matrix
 */
#include <stdio.h>
#include <stdlib.h>
#include <immintrin.h>

/* matrix structure */
typedef struct {
    size_t n_col;
    size_t n_row;
    float *data;
} matrix_t;

/* Useful Macros */
#define MATRIX_ELEMET(A, row, col) A->data[(row) * A->n_col + col]
#define MIN(x, y) x > y ? y : x
#define MAX_SIZE 200000000

matrix_t* construct_matrix(size_t n_row, size_t n_col) {
    if(n_row*n_col > MAX_SIZE) {
        printf("Yeah nah, that to much matrix.\n");
        return NULL;
    }

    matrix_t *A = malloc(sizeof(matrix_t));
    A->n_row = n_row;
    A->n_col = n_col;
    A->data = calloc(n_col*n_row, sizeof(float));
    
    return A;
}

void free_matrix(matrix_t *A) {
    if (A) {
        free(A->data);
        free(A);
    }
}

void print_matrix(matrix_t *A) {
    printf("[ \n");
    for (size_t i = 0; i < A->n_row; i++) {
        for (size_t j = 0; j < A->n_col; j++) {
            printf("  %.1f ", MATRIX_ELEMET(A, i, j)); 
        }
        printf("\n");
    }
    printf("]\n");
}

matrix_t* add_matrix(matrix_t *A, matrix_t *B) {
    /* First check the matrices are the same sie, if not, refuse to do it */
    if ((A->n_col != B->n_col) || (A->n_row != B->n_row)) {
        printf("Matrices do not have matching dimentions, additin refused.\n");
        return NULL;
    }

    matrix_t *sol = construct_matrix(A->n_row, A->n_col);
    for (size_t i = 0; i < A->n_row; i++) {
            for (size_t j = 0; j < A->n_col; j++) {
            MATRIX_ELEMET(sol, i, j) = MATRIX_ELEMET(A, i, j) + MATRIX_ELEMET(B, i, j);
        }
    }

    return sol;
}

matrix_t* scalar_multiply(float s, matrix_t *A) {
    matrix_t *sol = construct_matrix(A->n_row, A->n_col);
    for (size_t i = 0; i < A->n_row; i++) {
            for (size_t j = 0; j < A->n_col; j++) {
            MATRIX_ELEMET(sol, i, j) = s * MATRIX_ELEMET(A, i, j);
        }
    }

    return sol;
}

/* An optimised apraoch */
#define RA 6
#define RB 16
#define KC 240  // 256
#define MC 120  // 240   multiple of RA
#define NC 1920 // 1920  multiple of RB, sized to L3
// TO DO:
// Make mult solvers for GEPP, GEMP, GEPM, GEBP, GEPB, GEPDOT, GEBB 
// Update to use _MM512 if the computer is compatible
/* The inner kernel for matrix multiplication */
static inline void mult_matrix_kernel(
    const matrix_t * restrict A, 
    const matrix_t * restrict B,  // Want these two to take the float *
    matrix_t * C, const size_t tk, 
    const size_t tn, const size_t tm, 
    const size_t kc, const size_t lda, // lda and ldb should be based on the packed matrices
    const size_t ldb, const size_t ldc) {
    __m256 B0;
    __m256 B1;
    __m256 V;

    /* Defining some direct references */
    const float *a0 = &MATRIX_ELEMET(A, tm, tk); 
    const float *b  = &MATRIX_ELEMET(B, tk, tn); // These two should come from the float * now
    const float *a1 = a0 + lda;
    const float *a2 = a1 + lda;
    const float *a3 = a2 + lda;
    const float *a4 = a3 + lda;
    const float *a5 = a4 + lda;
    float *c0 = &MATRIX_ELEMET(C, tm, tn);
    float *c1 = c0 + ldc;
    float *c2 = c1 + ldc;
    float *c3 = c2 + ldc;
    float *c4 = c3 + ldc;
    float *c5 = c4 + ldc;

    /* 
     * Setting up the acumilators to make the 6x16 tile of C,
     * each row is made of 2 8 float wide vectors. 
     */
    __m256 C00 = _mm256_setzero_ps();
    __m256 C10 = _mm256_setzero_ps();
    __m256 C20 = _mm256_setzero_ps();
    __m256 C30 = _mm256_setzero_ps();
    __m256 C40 = _mm256_setzero_ps();
    __m256 C50 = _mm256_setzero_ps();
    __m256 C01 = _mm256_setzero_ps();
    __m256 C11 = _mm256_setzero_ps();
    __m256 C21 = _mm256_setzero_ps();
    __m256 C31 = _mm256_setzero_ps();
    __m256 C41 = _mm256_setzero_ps();
    __m256 C51 = _mm256_setzero_ps();

    for(size_t k = 0; k < kc; k++, b += ldb) {
        /* Load the k'th row of B */        
        B0 = _mm256_loadu_ps(b);
        B1 = _mm256_loadu_ps(b + 8);

        V = _mm256_broadcast_ss(a0 + k);
        C00 = _mm256_fmadd_ps(V, B0, C00);
        C01 = _mm256_fmadd_ps(V, B1, C01);

        V = _mm256_broadcast_ss(a1 + k);
        C10 = _mm256_fmadd_ps(V, B0, C10);
        C11 = _mm256_fmadd_ps(V, B1, C11);

        
        V = _mm256_broadcast_ss(a2 + k);
        C20 = _mm256_fmadd_ps(V, B0, C20);
        C21 = _mm256_fmadd_ps(V, B1, C21);

        V = _mm256_broadcast_ss(a3 + k);
        C30 = _mm256_fmadd_ps(V, B0, C30);
        C31 = _mm256_fmadd_ps(V, B1, C31);
        
        V = _mm256_broadcast_ss(a4 + k);
        C40 = _mm256_fmadd_ps(V, B0, C40);  
        C41 = _mm256_fmadd_ps(V, B1, C41);
        
        V = _mm256_broadcast_ss(a5 + k);
        C50 = _mm256_fmadd_ps(V, B0, C50);
        C51 = _mm256_fmadd_ps(V, B1, C51);
    }

    /* Actually put it in C now */
    _mm256_storeu_ps(c0    , _mm256_add_ps(_mm256_loadu_ps(c0)  , C00));
    _mm256_storeu_ps(c0 + 8, _mm256_add_ps(_mm256_loadu_ps(c0+8), C01));
    _mm256_storeu_ps(c1    , _mm256_add_ps(_mm256_loadu_ps(c1)  , C10));
    _mm256_storeu_ps(c1 + 8, _mm256_add_ps(_mm256_loadu_ps(c1+8), C11));
    _mm256_storeu_ps(c2    , _mm256_add_ps(_mm256_loadu_ps(c2)  , C20));
    _mm256_storeu_ps(c2 + 8, _mm256_add_ps(_mm256_loadu_ps(c2+8), C21));
    _mm256_storeu_ps(c3    , _mm256_add_ps(_mm256_loadu_ps(c3)  , C30));
    _mm256_storeu_ps(c3 + 8, _mm256_add_ps(_mm256_loadu_ps(c3+8), C31));
    _mm256_storeu_ps(c4    , _mm256_add_ps(_mm256_loadu_ps(c4)  , C40));
    _mm256_storeu_ps(c4 + 8, _mm256_add_ps(_mm256_loadu_ps(c4+8), C41));
    _mm256_storeu_ps(c5    , _mm256_add_ps(_mm256_loadu_ps(c5)  , C50));
    _mm256_storeu_ps(c5 + 8, _mm256_add_ps(_mm256_loadu_ps(c5+8), C51));
}

////////////////////////////////////////////////////////////////////////////////////////////////
/* This section is kinda broken and not implemented. */
/* Packs the kc x nc section of B */
static float* pack_B(matrix_t *B, size_t kc, size_t nc, size_t jc, size_t k) {
    const float *B_data = &MATRIX_ELEMET(B, k, jc);
    float *B_packed = calloc(KC*RB, sizeof(float));

    for(size_t r = 0; r < kc; r++) {
        for(size_t c = 0; c < nc; c++) {
            B_packed[r*nc + c] = B_data[r*B->n_col + c];
        }
    }
    return B_packed;
}

/* Packs the mc x kc section of A */
static float* pack_A(matrix_t *A, size_t mc, size_t kc, size_t k, size_t ic) {
    const float *A_data = &MATRIX_ELEMET(A, ic, k);
    float *A_packed = calloc(RA*KC, sizeof(float));

    for(size_t r = 0; r < mc; r++) {
        for(size_t c = 0; c < kc; c++) {
            A_packed[r*kc + c] = A_data[r*A->n_col + c];
        }
    }
}
////////////////////////////////////////////////////////////////////////////////////////////////

matrix_t* multiply_matrix(matrix_t *A, matrix_t *B, matrix_t * C) {
    /* First check the matrices are compatable, if not, refuse to do it */
    if ((A->n_col != B->n_row)) {
        printf("Matrices are not compatable, multiplication refused.\n");
        return NULL;
    }

    matrix_t *sol = C;
    if(C == NULL) {
        matrix_t *sol = construct_matrix(A->n_row, B->n_col);
    }
    const size_t m_tiled = A->n_row - A->n_row%RA;
    const size_t n_tiled = B->n_col - B->n_col%RB;
    const size_t lda = A->n_col;
    const size_t ldb = B->n_col;
    const size_t ldc = sol->n_col;

    /* Solve the easily tiled section of C. */
    /* L3 Cache blocking, KC x NC. */
    for(size_t jc = 0; jc < n_tiled; jc += NC) {
        const size_t nc = MIN(NC, n_tiled - jc);
        for(size_t k = 0; k < A->n_col; k += KC) {         
            const size_t kc = MIN(KC, A->n_col - k);

            /* L2 Cache blocking, MC x KC. */
            #pragma omp parallel for
            for(size_t ic = 0; ic < m_tiled; ic += MC) {
                const size_t mc = MIN(MC, m_tiled - ic);

                for(size_t nr = jc; nr < jc + nc; nr += RB) {
                    for(size_t mr = ic; mr < ic + mc; mr += RA) {
                        mult_matrix_kernel(A, B, sol, k, nr, mr, kc, lda, ldb, ldc);
                    }
                }
            }
        }
    }

    /* Defaulting back to nieve for the edges, could make this better. */
    for(size_t k = 0; k < A->n_col; k += KC) {
        const size_t kc = KC > (A->n_col - k) ? (A->n_col - k) : KC;
        /* Right edge. */
        for(size_t n = n_tiled; n < B->n_col; n++) {
            for(size_t m = 0; m < A->n_row; m++) {
                for(size_t kk = k; kk < k + kc; kk++) {
                    MATRIX_ELEMET(sol, m, n) += MATRIX_ELEMET(A, m, kk) * MATRIX_ELEMET(B, kk, n);
                }
            }
        }

        /* Bottom. */
        for(size_t n = 0; n < n_tiled; n++) {
            for(size_t m = m_tiled; m < A->n_row; m++) {
                for(size_t kk = k; kk < k + kc; kk++) {
                    MATRIX_ELEMET(sol, m, n) += MATRIX_ELEMET(A, m, kk) * MATRIX_ELEMET(B, kk, n);
                }
            }
        }
    }
    return sol;
}

/* Naive apprpach */
matrix_t* naive_multiply_matrix(matrix_t *A, matrix_t *B) {
    /* First check the matrices are compatable, if not, refuse to do it */
    if (A->n_col != B->n_row) {
        printf("Matrices are not compatable, multiplication refused.\n");
        return NULL;
    }

    matrix_t *sol = construct_matrix(A->n_row, B->n_col);
    for (size_t i = 0; i < sol->n_row; i++) {
        for (size_t j = 0; j < sol->n_col; j++) {
            for (size_t k = 0; k < A->n_col; k++) {
                MATRIX_ELEMET(sol, i, j) += MATRIX_ELEMET(A, i, k) * MATRIX_ELEMET(B, k, j);
            }
        }
    }

    return sol;
}

matrix_t* transpose(matrix_t *A) {
    matrix_t *sol = construct_matrix(A->n_col, A->n_row);

    #pragma omp parallel for
    for (size_t i = 0; i < A->n_row; i++) {
        for (size_t j = 0; j < A->n_col; j++) {
            MATRIX_ELEMET(sol, j, i) = MATRIX_ELEMET(A, i, j);
        }
    }

    return sol;
}

matrix_t* LU_decomp(matrix_t *A) {
    return NULL;
}

matrix_t* gaussian_elim() {
    return NULL;
}

matrix_t* eig_val() {
    return NULL;
}

matrix_t* eig_vec() {
    return NULL;
}

// Used for testing.
int main() {
    matrix_t *A = construct_matrix(10000, 10000);
    matrix_t *B = construct_matrix(10000, 10000);
    matrix_t *C = construct_matrix(10000, 10000);
    matrix_t *D = construct_matrix(10000, 10000);

    MATRIX_ELEMET(A, 1, 0) = 2.1;
    MATRIX_ELEMET(B, 0, 1) = 42.5;

    //print_matrix(A);
    //print_matrix(B);

    printf("---Optimised---\n");
    C = multiply_matrix(A, B, NULL);
    printf("Done\n");
    //print_matrix(C);

    printf("---Nieve---\n");
    D = naive_multiply_matrix(A, B);
    printf("Done\n");
    //print_matrix(D);

    return 0;
}
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

/* ============================================================
   TDMA solver (Thomas algorithm)
   ============================================================ */
double *tridag(const double *A, const double *B, const double *C,
               const double *R, double *U, int N)
{
    double *GAM = (double *)calloc(N, sizeof(double));
    if (!GAM) {
        perror("calloc GAM");
        exit(1);
    }

    double BET = B[0];
    if (BET == 0.0) {
        fprintf(stderr, "tridag: zero pivot at 0\n");
        exit(1);
    }

    U[0] = R[0] / BET;

    for (int j = 1; j < N; ++j) {
        GAM[j] = C[j - 1] / BET;
        BET    = B[j] - A[j] * GAM[j];
        if (BET == 0.0) {
            fprintf(stderr, "tridag: zero pivot at %d\n", j);
            exit(1);
        }
        U[j] = (R[j] - A[j] * U[j - 1]) / BET;
    }

    for (int j = N - 2; j >= 0; --j)
        U[j] -= GAM[j + 1] * U[j + 1];

    free(GAM);
    return U;
}

/* ============================================================
   I/O utilities (NOW: field[j][i] with size NJ x NI)
   ============================================================ */
void writeField(const char *filename, double **field, int NJ, int NI)
{
    FILE *fp = fopen(filename, "w");
    if (!fp) {
        printf("Error opening %s\n", filename);
        return;
    }

    for (int j = 0; j < NJ; j++) {
        for (int i = 0; i < NI; i++)
            fprintf(fp, "%lf ", field[j][i]);
        fprintf(fp, "\n");
    }

    fclose(fp);
}

void matrixlogger2d(double **matrix, int NJ, int NI)
{
    for (int j = 0; j < NJ; j++) {
        for (int i = 0; i < NI; i++)
            printf("%lf\t", matrix[j][i]);
        printf("\n");
    }
}

/* ============================================================
   Allocation: matrix[NJ][NI] so access is matrix[j][i]
   ============================================================ */
double **matrixallocation(int NJ, int NI)
{
    double **matrix = (double **)calloc(NJ, sizeof(double *));
    for (int j = 0; j < NJ; j++)
        matrix[j] = (double *)calloc(NI, sizeof(double));
    return matrix;
}

/* ============================================================
   ADI solver for Poisson equation (ψ)
   IMPORTANT: now everything is phi[j][i] (NJ x NI)
   ============================================================ */
/* ============================================================
   ADI solver for Poisson equation (ψ)
   IMPORTANT: now everything is phi[j][i] (NJ x NI)
   ============================================================ */
void lisolv(int NI, int NJ,
            double **ae, double **aw,
            double **an, double **as,
            double **ap, double **su,
            double **phi)
{
    double bet;
    double *a, *b, *c, *r, *gam;

    /* ----------------- 1st sweep: solve along j (y) for each i -----------------
       Here we keep the structure but indices are phi[j][i].
       We loop i fixed, solve for j.
    *///W-E sweep
    a   = (double *)calloc(NJ, sizeof(double));
    b   = (double *)calloc(NJ, sizeof(double));
    c   = (double *)calloc(NJ, sizeof(double));
    r   = (double *)calloc(NJ, sizeof(double));
    gam = (double *)calloc(NJ, sizeof(double));

    for (int i = 1; i < NI - 1; i++) {

        if (ap[0][i] == 0.0) exit(1);

        // bet       = b[0];
        // phi[0][i]=(su[0][i]+ae[0][i]*phi[0][i+1]+aw[0][i]*phi[0][i-1])/bet;
        for (int j = 0; j <= NJ - 1; j++) {
            a[j] = -as[j][i];
            b[j] =  ap[j][i];
            c[j] = -an[j][i];
            r[j] =  su[j][i]
                  + ae[j][i] * phi[j][i + 1]
                  + aw[j][i] * phi[j][i - 1];
        }
        bet       = b[0];
        phi[0][i] = r[0] / bet;


        for (int j = 1; j <= NJ - 1; j++) {
            gam[j] = c[j - 1] / bet;
            bet    = b[j] - a[j] * gam[j];
            if (bet == 0.0) exit(1);

            phi[j][i] = (r[j] - a[j] * phi[j - 1][i]) / bet;
        }

        for (int j = NJ - 2; j >= 0; j--)
            phi[j][i] -= gam[j + 1] * phi[j + 1][i];
    }

    free(a); free(b); free(c); free(r); free(gam);

    /* ----------------- 2nd sweep: solve along i (x) for each j ----------------- */
    //N-S sweep
    a   = (double *)calloc(NI, sizeof(double));
    b   = (double *)calloc(NI, sizeof(double));
    c   = (double *)calloc(NI, sizeof(double));
    r   = (double *)calloc(NI, sizeof(double));
    gam = (double *)calloc(NI, sizeof(double));

    for (int j = 1; j < NJ - 1; j++) {

        if (ap[j][0] == 0.0) exit(1);

        for (int i = 0; i <= NI - 1; i++) {
            a[i] = -aw[j][i];
            b[i] =  ap[j][i];
            c[i] = -ae[j][i];
            r[i] =  su[j][i]
                  + an[j][i] * phi[j + 1][i]
                  + as[j][i] * phi[j - 1][i];
        }  
        bet       = b[0];
        phi[j][0] = r[0] / bet;


        for (int i = 1; i <= NI - 1; i++) {
            gam[i] = c[i - 1] / bet;
            bet    = b[i] - a[i] * gam[i];
            if (bet == 0.0) exit(1);

            phi[j][i] = (r[i] - a[i] * phi[j][i - 1]) / bet;
        }

        for (int i = NI - 2; i >= 0; i--)
            phi[j][i] -= gam[i + 1] * phi[j][i + 1];
    }

    free(a); free(b); free(c); free(r); free(gam);
}

/* ============================================================
   MAIN  (ALL fields are [j][i] with size NJ x NI)
   ============================================================ */
int main(void)
{

    int    NI = 121, NJ = 121, NT = 1000000;
    double DT = 0.001;
    double H  = 0.08;
    double L  = 0.10;
    double U0 = 0.035;
    double viscosity = 7e-6;
    double Re = (U0*L) / viscosity;

    double DX = 1.0 / (NI - 1);
    double DY = (H / L) / (NJ - 1);

    /* --- fields (NJ x NI) --- */
    double **psi       = matrixallocation(NJ, NI);
    double **omegaold  = matrixallocation(NJ, NI);
    double **omegahalf = matrixallocation(NJ, NI);
    double **omeganew  = matrixallocation(NJ, NI);
    double **Ap        = matrixallocation(NJ, NI);
    double **Ae        = matrixallocation(NJ, NI);
    double **Aw        = matrixallocation(NJ, NI);
    double **An        = matrixallocation(NJ, NI);
    double **As        = matrixallocation(NJ, NI);
    double **u         = matrixallocation(NJ, NI);
    double **v         = matrixallocation(NJ, NI);
    double **p         = matrixallocation(NJ, NI);
    double **S         = matrixallocation(NJ, NI);

    int ksweeps = 5;

    /* --- ADI work arrays --- */
    double *aw1  = (double *)calloc(NI, sizeof(double));
    double *ap1  = (double  *)calloc(NI, sizeof(double));
    double *ae1  = (double  *)calloc(NI, sizeof(double));
    double *an1  = (double  *)calloc(NI, sizeof(double));
    double *as1  = (double  *)calloc(NI, sizeof(double));
    double *ap1c = (double  *)calloc(NI, sizeof(double));
    double *RHS1 = (double  *)calloc(NI, sizeof(double));

    double *aw2  = (double *)calloc(NJ, sizeof(double));
    double *ap2  = (double *)calloc(NJ, sizeof(double));
    double *ae2  = (double *)calloc(NJ, sizeof(double));
    double *as2  = (double *)calloc(NJ, sizeof(double));
    double *an2  = (double *)calloc(NJ, sizeof(double));
    double *ap2c = (double *)calloc(NJ, sizeof(double));
    double *RHS2 = (double *)calloc(NJ, sizeof(double));

    double *sol1 = (double *)calloc(NI, sizeof(double));
    double *sol2 = (double *)calloc(NJ, sizeof(double));

    /* ============================================================
       TIME LOOP
       ============================================================ */
    for (int t = 0; t < NT; ++t) {

        /* -------- Poisson coefficients for ψ -------- */
        for (int j = 0; j < NJ; j++) {
            Ap[j][0]      = 1.0;//aristeros toixos
            Ap[j][NI - 1] = 1.0;//dejios toixos

            Ae[j][0] = Aw[j][0] = An[j][0] = As[j][0] = 0.0;//aristeros toixos
            Ae[j][NI - 1] = Aw[j][NI - 1] = An[j][NI - 1] = As[j][NI - 1] = 0.0;//dejios toixos
        }

        for (int i = 0; i < NI; i++) {
            Ap[0][i]      = 1.0;//kato toixos
            Ap[NJ - 1][i] = 1.0;//kato toixos

            Ae[0][i] = Aw[0][i] = An[0][i] = As[0][i] = 0.0;//eleftheri epifaneia
            Ae[NJ - 1][i] = Aw[NJ - 1][i] = An[NJ - 1][i] = As[NJ - 1][i] = 0.0;//eleftheri epifaneia
        }
            //eswterika shmeia
        for (int j = 1; j < NJ - 1; j++)
            for (int i = 1; i < NI - 1; i++) {
                Ap[j][i] = 2.0 * (1.0 / (DX * DX) + 1.0 / (DY * DY));
                Aw[j][i] = Ae[j][i] = 1.0 / (DX * DX);
                As[j][i] = An[j][i] = 1.0 / (DY * DY);
            }

        /* -------- ω boundary conditions (NOW: omegaold[j][i]) -------- */
        for (int j = 0; j < NJ; j++) {
            omegaold[j][0]      = 2.0 * (psi[j][0]      - psi[j][1])      / (DX * DX);//aristeros toixos
            omegaold[j][NI - 1] = 2.0 * (psi[j][NI - 1] - psi[j][NI - 2]) / (DX * DX);//dejios toixos
        }

        for (int i = 0; i < NI; i++) {
            omegaold[0][i]      = 2.0 * (psi[0][i]      - psi[1][i])      / (DY * DY);//kato toixos
            omegaold[NJ - 1][i] = 2.0 * (psi[NJ - 1][i] - psi[NJ - 2][i] - DY) / (DY * DY);//eleftheri epifaneia
        }

        /* -------- Solve ψ -------- */
        for (int j = 1; j < NJ - 1; j++)
            for (int i = 1; i < NI - 1; i++)
                S[j][i] = omegaold[j][i];

        for (int k = 0; k < ksweeps; k++)
            lisolv(NI, NJ, Ae, Aw, An, As, Ap, S, psi);

        /* -------- Velocity field -------- */
        for (int i = 0; i < NI; i++) {
            u[0][i]      = 0.0; v[0][i]      = 0.0; //κάτω τόιχος
            u[NJ - 1][i] = 1; v[NJ - 1][i] = 0.0;//ελέυθερη επιφάνεια
        }

        for (int j = 0; j < NJ; j++) {
            u[j][0]      = 0.0; v[j][0]      = 0.0;//αριστερός τοίχος 
            u[j][NI - 1] = 0.0; v[j][NI - 1] = 0.0;//δεξιός τοίχος
        }

        for (int j = 1; j < NJ - 1; j++)
            for (int i = 1; i < NI - 1; i++) {
                u[j][i] =  (psi[j + 1][i] - psi[j - 1][i]) / (2.0 * DY);
                v[j][i] = -(psi[j][i + 1] - psi[j][i - 1]) / (2.0 * DX);
            }

        /* -------- ADI for ω -------- */
        /* ---- step 1: implicit in y (solve along j) for each i ---- */
        for (int i = 1; i < NI - 1; i++) {

            ap2[0]  = 1.0;
            as2[0]  = 0.0;
            an2[0]  = 0.0;
            RHS2[0] = 2.0 * (psi[0][i] - psi[1][i]) / (DY * DY);

            for (int j = 1; j < NJ - 1; j++) {
                ap2[j] = 2.0 * ((1.0 / DT) + (1.0 / (Re * DY * DY)));
                as2[j] = -v[j][i] / (2.0 * DY) - 1.0 / (Re * DY * DY);
                an2[j] =  v[j][i] / (2.0 * DY) - 1.0 / (Re * DY * DY);

                aw2[j]  =  u[j][i] / (2.0 * DX) + 1.0 / (Re * DX * DX);
                ae2[j]  = -u[j][i] / (2.0 * DX) + 1.0 / (Re * DX * DX);
                ap2c[j] = 2.0 * ((1.0 / DT) - (1.0 / (Re * DX * DX)));

                RHS2[j] = aw2[j]  * omegaold[j][i - 1]
                        + ae2[j]  * omegaold[j][i + 1]
                        + ap2c[j] * omegaold[j][i];
            }

            ap2[NJ - 1]  = 1.0;
            as2[NJ - 1]  = 0.0;
            an2[NJ - 1]  = 0.0;
            RHS2[NJ - 1] = 2.0 * (psi[NJ - 1][i] - psi[NJ - 2][i] - DY) / (DY * DY);

            tridag(as2, ap2, an2, RHS2, sol2, NJ);

            for (int j = 0; j < NJ; j++)
                omegahalf[j][i] = sol2[j];
        }
        /* ---- step 2: implicit in x (solve along i) for each j ---- */
        for (int j = 1; j < NJ - 1; j++) {

            aw1[0]  = 0.0;
            ae1[0]  = 0.0;
            ap1[0]  = 1.0;
            RHS1[0] = 2.0 * (psi[j][0] - psi[j][1]) / (DX * DX);

            for (int i = 1; i < NI - 1; i++) {
                ap1[i] = 2.0 * ((1.0 / DT) + (1.0 / (Re * DX * DX)));
                aw1[i] = -u[j][i] / (2.0 * DX) - 1.0 / (Re * DX * DX);
                ae1[i] =  u[j][i] / (2.0 * DX) - 1.0 / (Re * DX * DX);

                an1[i] = -v[j][i] / (2.0 * DY) + 1.0 / (Re * DY * DY);
                as1[i] =  v[j][i] / (2.0 * DY) + 1.0 / (Re * DY * DY);

                ap1c[i] = 2.0 * ((1.0 / DT) - (1.0 / (Re * DY * DY)));

                RHS1[i] = ap1c[i] * omegahalf[j][i]
                        + an1[i]  * omegahalf[j + 1][i]
                        + as1[i]  * omegahalf[j - 1][i];
            }

            ap1[NI - 1]  = 1.0;
            aw1[NI - 1]  = 0.0;
            ae1[NI - 1]  = 0.0;
            RHS1[NI - 1] = 2.0 * (psi[j][NI - 1] - psi[j][NI - 2]) / (DX * DX);

            tridag(aw1, ap1, ae1, RHS1, sol1, NI);

            for (int i = 0; i < NI; i++)
                omeganew[j][i] = sol1[i];
        }
        /* ---- Re-apply BCs on ω^{n+1} ---- */
        for (int j = 0; j < NJ; j++) {
            omeganew[j][0]      = 2.0 * (psi[j][0]      - psi[j][1])      / (DX * DX);
            omeganew[j][NI - 1] = 2.0 * (psi[j][NI - 1] - psi[j][NI - 2]) / (DX * DX);
        }

        for (int i = 0; i < NI; i++) {
            omeganew[0][i]      = 2.0 * (psi[0][i]      - psi[1][i])      / (DY * DY);
            omeganew[NJ - 1][i] = 2.0 * (psi[NJ - 1][i] - psi[NJ - 2][i] - DY) / (DY * DY);
        }

        /* --- convergence check & print --- */
        double maxOmegaDiff = 0.0;
        double maxOmegaRate = 0.0;

        for (int j = 1; j < NJ - 1; j++)
            for (int i = 1; i < NI - 1; i++) {
                double diff = fabs(omeganew[j][i] - omegaold[j][i]);
                if (diff > maxOmegaDiff) maxOmegaDiff = diff;
                if (diff / DT > maxOmegaRate) maxOmegaRate = diff / DT;
            }

        if (t % 1 == 0) {
            printf("t = %5d | max(|w^(n+1)-w^n|) = %.3e | max(|dw/dt|) = %.3e\n",
                   t, maxOmegaDiff, maxOmegaRate);
        }

        if (maxOmegaDiff < 1e-8) {
            printf("\n>>> CONVERGED at timestep %d <<<\n", t);
            break;
        }

        /* swap ω */
        double **tmp = omegaold;
        omegaold = omeganew;
        omeganew = tmp;
    }

    /* -------- output -------- */
    //writeField("psi_101_Re2.txt",   psi,      NJ, NI);
    //writeField("omega_101_Re2.txt", omegaold, NJ, NI);
    //writeField("u_101_Re2.txt",     u,        NJ, NI);
    //writeField("v_101_Re2.txt",     v,        NJ, NI);

    return 0;
}

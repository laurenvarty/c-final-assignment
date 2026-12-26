//=========================
// Final Project Lauren Varty
// Option 2 - Predator Prey model
//=========================

//here i am setting up the programs i will be using
#include <stdio.h>
#include <math.h>

//PARAMETERS FOR 2-SPECIES MODEL==============================
//here i define the parameters for the two species model according to the equations
#define ALPHA 1.0      // prey growth rate
#define BETA 0.1       // predation rate
#define GAMMA 1.5      // predator death rate
#define DELTA 0.075    // predator reproduction rate

//PARAMETERS FOR 3-SPECIES MODEL==============================
//I am doing the same here as before just for the new set of variables
#define SIGMA 0.05
#define THETA 0.02
#define MU 0.02
#define EPS 0.6
#define M_DEATH 0.3
#define BETA_XY 0.04
#define GAMMA_Y 0.15
#define DELTA_Y 0.004

//2-SPECIES LOTKA-VOLTERRA SYSTEM=============================
//here the Lokta-Volterra equations are established, all variables are doubles for higher accuracy.
//(void)t is used to prevent an uneccessary warning
void lotka_volterra(double t, double x, double y, double *dxdt, double *dydt) {
    (void)t;
*dxdt = ALPHA * x - BETA * x * y;
*dydt = DELTA * x * y - GAMMA * y;

// for testing (saturating predation term)
//#define H 0.1 (handling time)
//double pred = (BETA * x * y) / (1.0 + H * x);
//*dxdt = ALPHA * x - pred;
//*dydt = DELTA * pred - GAMMA * y;
}

//3-SPECIES LOTKA-VOLTERRA SYSTEM=============================
void three_species(double t, double z, double x, double y,
                   double *dzdt, double *dxdt, double *dydt) {
    (void)t;


*dzdt = SIGMA * z - THETA * z * x;
*dxdt = MU * EPS * z * x - BETA_XY * x * y - M_DEATH * x;
*dydt = DELTA_Y * x * y - GAMMA_Y * y;

// for testing (saturating predation terms)
//#define H_ZX 0.05   // handling time for z-x interaction
//#define H_XY 0.05   // handling time for x-y interaction
//double pred_zx = (THETA * z * x) / (1.0 + H_ZX * z);
//double pred_xy = (BETA_XY * x * y) / (1.0 + H_XY * x);
//*dzdt = SIGMA * z - pred_zx;
// *dxdt = MU * EPS * pred_zx - pred_xy - M_DEATH * x;
// *dydt = DELTA_Y * pred_xy - GAMMA_Y * y;
}



//RK4 FOR 2-SPECIES===========================================
//here the Runge–Kutta equations are established, all variables are doubles for higher accuracy.
//Reason for the RK4 method is given in report.
void rk4_2(double *x, double *y, double t, double h) {
    double k1x, k1y, k2x, k2y, k3x, k3y, k4x, k4y;

    lotka_volterra(t, *x, *y, &k1x, &k1y);
    lotka_volterra(t + h/2, *x + h*k1x/2, *y + h*k1y/2, &k2x, &k2y);
    lotka_volterra(t + h/2, *x + h*k2x/2, *y + h*k2y/2, &k3x, &k3y);
    lotka_volterra(t + h, *x + h*k3x, *y + h*k3y, &k4x, &k4y);

    *x += h * (k1x + 2*k2x + 2*k3x + k4x)/6.0;
    *y += h * (k1y + 2*k2y + 2*k3y + k4y)/6.0;
}

//RK4 FOR 3-SPECIES===========================================
//same again just for three species
void rk4_3(double *z, double *x, double *y, double t, double h) {
    double k1z, k1x, k1y, k2z, k2x, k2y, k3z, k3x, k3y, k4z, k4x, k4y;

    three_species(t, *z, *x, *y, &k1z, &k1x, &k1y);
    three_species(t + h/2, *z + h*k1z/2, *x + h*k1x/2, *y + h*k1y/2, &k2z, &k2x, &k2y);
    three_species(t + h/2, *z + h*k2z/2, *x + h*k2x/2, *y + h*k2y/2, &k3z, &k3x, &k3y);
    three_species(t + h, *z + h*k3z, *x + h*k3x, *y + h*k3y, &k4z, &k4x, &k4y);

    *z += h * (k1z + 2*k2z + 2*k3z + k4z)/6.0;
    *x += h * (k1x + 2*k2x + 2*k3x + k4x)/6.0;
    *y += h * (k1y + 2*k2y + 2*k3y + k4y)/6.0;
}

//FIXED POINTS + NUMERICAL STABILITY=========================
//here the fixed points and stability values are being found. The fixed points are found using
//the eqautions stated in the report, the stability values are found using the eigenvalue equation
//which uses the trace and determinant of the matrix, set up as doubles in the fixed point 2 section.
//λ = (trace ± sqrt(trace^2 - 4*det))/2
void analyse_fixed_points(void) {
    printf("\n====================================================\n");
    printf(" FIXED POINTS AND NUMERICAL STABILITY (2-SPECIES)\n");
    printf("====================================================\n");

//fixed point 1: (0,0)
    double lambda1 = ALPHA;
    double lambda2 = -GAMMA;
    printf("Fixed point 1: (0.000, 0.000)\n");
    printf("  → Eigenvalues: λ1=%.3f, λ2=%.3f → Saddle point (unstable)\n\n", lambda1, lambda2);

//fixed point 2: (γ/δ, α/β)
    double x2 = GAMMA / DELTA;
    double y2 = ALPHA / BETA;
    double a = ALPHA - BETA*y2;    // 0
    double b = -BETA*x2;           // -2
    double c = DELTA*y2;           // 0.75
    double d = DELTA*x2 - GAMMA;   // 0
    double trace = a + d;          // 0
    double det = a*d - b*c;        // 1.5
    double imag = sqrt(det - (trace/2)*(trace/2));
    printf("Fixed point 2: (%.3f, %.3f)\n", x2, y2);
    printf("  → Eigenvalues: λ = ±%.3fi → Centre (neutrally stable)\n", imag);
    printf("  → Nearby solutions form closed loops (periodic cycles)\n\n");
}

//ESTIMATE PERIOD FROM NUMERICAL PEAKS========================
//this sums all of the time values where x is at a peak and also sums 1 for each peak, then
//divides the sum of the times by the count to get a period estimate
double estimate_period(double *time, double *x, int n) {
    int last_peak=-1;
    double sum_periods=0.0;
    int count=0;

    for(int i=1;i<n-1;i++){
        if(x[i] > x[i-1] && x[i] > x[i+1]){
            if(last_peak!=-1){
                sum_periods += time[i] - time[last_peak];
                count++;
            }
            last_peak=i;
        }
    }
    return (count>0) ? sum_periods/count : -1.0;
}

//MAIN PROGRAM================================================
//this is the main function of the program, it asks the user to make a choice of two or three species
//by inputing 1 or 2 then if an invalid input is used, will loop the program. The text file used to
//print the results so python can plot the data is then opened in write mode, using the exact location.
//After this the fin al results are printed depending on the model selected.
//As this is such a large section more comments are made throughout.
int main(void) {
    int choice=0;
    while(choice!=1 && choice!=2){
        printf("Choose model:\n1 = 2-species Lotka-Volterra\n2 = 3-species food chain\nEnter choice: ");
        if(scanf("%d",&choice)!=1){int c; while((c=getchar())!='\n' && c!=EOF){} choice=0;}
        if(choice!=1 && choice!=2) printf("Invalid selection. Try again.\n\n");
    }
    
    const char *username="lauren";
    char path[512];
    snprintf(path,sizeof(path),"/Users/%s/Documents/uni docs/programming/year 2/assignment 1/exam_marks.txt", username);
    
    FILE *fp=fopen(path,"w");
    if(!fp){ perror("Failed to open output file"); return 1; }
    
    printf("Saving results to: %s\n", path);
    
    double t=0.0, t_end=30.0, h=0.1;
    
    if(choice == 1) {
        analyse_fixed_points();
        
        fprintf(fp, "t,x,y\n");
        
//initial populations of each species
        double x = 10.0; // prey
        double y = 5.0;  // predator
        
//arrays to store values for estimating period
        double times[10000]; // time points
        double xs[10000];    // prey population at each time point
        int idx = 0;         // index for arrays
        
        printf("    t      \t prey(x)\t predator(y)\n");
        
//simulation loop, prints values in xcode then to text file
        while(t <= t_end && idx < 10000) {
            printf("%8.3f\t%8.3f\t%8.3f\n", t, x, y);
            fprintf(fp, "%0.3f,%0.3f,%0.3f\n", t, x, y);
            
//saves the values to arrays for period estimation later
            times[idx] = t; // save current time
            xs[idx] = x;    // save current prey population
            idx++;          // move to next position in array
            
//adds to or takes from population usig RK4
            rk4_2(&x, &y, t, h);
//add one step of time
            t = t + h;
        }
        
//estimate period of oscillations from the peaks of prey population
        double period = estimate_period(times, xs, idx);
        if(period > 0)
            printf("\nEstimated numerical period of oscillation: %.3f\n", period);
        else
            printf("\nCould not estimate period.\n");
        
    } else {
//3-species food chain model
        fprintf(fp, "t,z,x,y\n");
        
//initial populations for 3 species
        double z = 40.0; // primary prey
        double x = 20.0; // intermediate predator
        double y = 10.0; // top predator
        
        printf("    t      \t z(primary)\t x(intermediate)\t y(predator)\n");
        
        while(t <= t_end) {
//print and save populations at current time to xcode then text file
            printf("%8.3f\t%8.3f\t%8.3f\t%8.3f\n", t, z, x, y);
            fprintf(fp, "%0.3f,%0.3f,%0.3f,%0.3f\n", t, z, x, y);
            
//update populations using RK4 method
            rk4_3(&z, &x, &y, t, h);
            t = t + h;
        }
    }
    
//close the file
    fclose(fp);
    
    return 0;
}

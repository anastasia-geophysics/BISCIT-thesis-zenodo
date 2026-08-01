#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <ctime>
#include <fftw3.h>
#include <omp.h>
#include <string.h>
#define PI2 6.283185307

float travel_time(float sx, float sz, float rx, float rz, float vel)
{
    return sqrtf( (sx-rx)*(sx-rx) + (sz-rz)*(sz-rz) ) / vel ;
}
inline void revert(float *x, int size) 
{
    float tmp, stop=size/2;
    for(int idx1=0, idx2=size-1; idx1<stop; ++idx1,--idx2) {
        tmp = x[idx1];
        x[idx1] = x[idx2];
        x[idx2] = tmp;
    }
    return;
}
inline void roll_right(float *x, int size, int right_shift)
{
    int tmp = size-right_shift;
    revert(x, tmp);
    revert(x+tmp, right_shift);
    revert(x, size);
    return;
}

int main()
{
    float vel;
    float x1, z1, x2, z2; // rcv location
    //float r1, r2; // radius
    //float a1, a2; // deg
    float xmin, xmax;
    float zmin, zmax;
    int nsrc;
    float dt, total_t;
    int nt;
    char fnm_f1[256], fnm_f2[256], fnm_sx[256], fnm_sz[256];
    fprintf(stdout, "velocity:\n");
    scanf("%f", &vel);
    fprintf(stdout, "location of two receivers (x1, z1, x2, z2):\n");
    scanf("%f %f %f %f", &x1, &z1, &x2, &z2);
    /*
    fprintf(stdout, "radius range: \n");
    scanf("%f %f", &r1, &r2);
    fprintf(stdout, "angle range (degree):\n");
    scanf("%f %f", &a1, &a2);
    */
    fprintf(stdout, "src x range: \n");
    scanf("%f %f", &xmin, &xmax);
    fprintf(stdout, "src z range:\n");
    scanf("%f %f", &zmin, &zmax);
    fprintf(stdout, "number of sources:\n");
    scanf("%d", &nsrc);
    fprintf(stdout, "dt, and time length:\n");
    scanf("%f %f", &dt, &total_t);
    fprintf(stdout, "output filename for f1:\n");
    scanf("%s", fnm_f1);
    fprintf(stdout, "output filename for f2:\n");
    scanf("%s", fnm_f2);
    fprintf(stdout, "output filename for src x coordinates:\n");
    scanf("%s", fnm_sx);
    fprintf(stdout, "output filename for src z coordinates:\n");
    scanf("%s", fnm_sz);

    /// src locations
    float *sx, *sz;
    sx = (float*) calloc(nsrc, sizeof(float) );
    sz = (float*) calloc(nsrc, sizeof(float) );
    // waveforms
    nt = (int)(total_t/dt);
    float *f1, *f2, *stf, *stf2;
    f1 = (float*) calloc(nt, sizeof(float) );
    f2 = (float*) calloc(nt, sizeof(float) );
    stf= (float*) calloc(nt, sizeof(float) );
    stf2= (float*) calloc(nt, sizeof(float) );
    float tmp_xrange = xmax- xmin;
    float tmp_zrange = zmax- zmin;
    float t1, t2;
    int it1, it2;
    srand(time(0));
    for (int isrc=0; isrc<nsrc; ++isrc)
    {
        sx[isrc] = float(rand()) /RAND_MAX * tmp_xrange + xmin;
        sz[isrc] = float(rand()) /RAND_MAX * tmp_zrange + zmin;
        t1 = travel_time(sx[isrc], sz[isrc], x1, z1, vel);
        t2 = travel_time(sx[isrc], sz[isrc], x2, z2, vel);
        it1 = int(t1/dt);
        it2 = int(t2/dt);
        for(int it=0; it<nt; ++it) { 
            stf[it] = float(rand()) / RAND_MAX-0.5; //stf
        }
        memcpy(stf2, stf, sizeof(float)*nt );
        //
        roll_right(stf, nt, it1);
        roll_right(stf2, nt, it2);
        //
        for (int it=0; it<nt; ++it) {
            f1[it] += stf[it];
            f2[it] += stf2[it];
        }
    }
    // output
    FILE *fp = fopen(fnm_f1, "wb");
    fwrite(f1, sizeof(float), nt, fp);
    fclose(fp);
    fp = fopen(fnm_f2, "wb");
    fwrite(f2, sizeof(float), nt, fp);
    fclose(fp);
    //
    fp = fopen(fnm_sx, "wb");
    fwrite(sx, sizeof(float), nsrc, fp);
    fclose(fp);
    fp = fopen(fnm_sz, "wb");
    fwrite(sz, sizeof(float), nsrc, fp);
    fclose(fp);
    //
    free(stf);
    free(stf2);
    free(sx);
    free(sz);
    return 0;
}
#include <math.h>
#include <stdint.h>
#include <string.h>

/* Same box grid and traversal as search.best_box. Time is nonnegative. */
void phase2_best_box(const double *t, const double *flux, int n,
                     const double *frequencies, int nf, int bins,
                     const int64_t *widths, int nw, double total, double *result) {
    int counts[bins], cumulative_count[2*bins+1], indices[n];
    double sums[bins], cumulative_flux[2*bins+1];
    double scales[n], best = 0;
    for (int i=9; i<=n-20; i++) scales[i] = sqrt((double)i*(n-i)/n);
    result[0] = 0;
    for (int j=0; j<nf; j++) {
        const double f = frequencies[j];
        memset(counts, 0, sizeof counts);
        memset(sums, 0, sizeof sums);
        for (int k=0; k<n; k++) {
            const double phase = t[k]*f;
            indices[k] = (int)((phase-(int)phase)*bins);
        }
        for (int k=0; k<n; k++) {
            const int b = indices[k];
            counts[b]++;
            sums[b] += flux[k];
        }
        cumulative_count[0] = 0;
        cumulative_flux[0] = 0;
        for (int b=0; b<2*bins; b++) {
            const int index = b < bins ? b : b-bins;
            cumulative_count[b+1] = cumulative_count[b]+counts[index];
            cumulative_flux[b+1] = cumulative_flux[b]+sums[index];
        }
        for (int w=0; w<nw; w++) {
            const int width = (int)widths[w];
            for (int start=0; start<bins; start++) {
                const int stop = start+width;
                const int inside = cumulative_count[stop]-cumulative_count[start];
                const int outside = n-inside;
                if (inside < 9 || outside < 20) continue;
                const double delta = total*inside/n - (cumulative_flux[stop]-cumulative_flux[start]);
                const double score = delta/scales[inside];
                if (score > best) {
                    best = score;
                    result[0] = score;
                    result[1] = 1/f;
                    result[2] = (start+.5*width)/bins;
                    result[3] = (double)width/bins;
                }
            }
        }
    }
}

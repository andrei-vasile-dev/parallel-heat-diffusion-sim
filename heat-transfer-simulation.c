#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <omp.h>

//define type of cells for clarity
#define TYPE_SOURCE 1
#define TYPE_BLOCKED 2
#define TYPE_BOUNDARY 3
#define TYPE_NORMAL 4

int rows, cols;
void save_to_file(int step, float (*grid)[cols]);

int main() {

    FILE *file = fopen("data2.txt", "r"); //open file in read mode
    if (!file) {
        printf("Error opening file\n");
        return -1;
    }

    char line[256];
    float p, t1, t3;

    // ==========PARSING FROM FILE==============
    while (fgets(line, sizeof(line), file)) {
        if (line[0] == '#' || line[0] == '\n')
            continue; //Ignore comments and blank lines

        if (strncmp(line, "p=", 2) == 0)
            sscanf(line, "p=%f", &p);
        else if (strncmp(line, "t1=", 3) == 0)
            sscanf(line, "t1=%f", &t1);
        else if (strncmp(line, "t3=", 3) == 0)
            sscanf(line, "t3=%f", &t3);
        else if (strncmp(line, "m=", 2) == 0) {
            sscanf(line, "m=%d %d", &rows, &cols);
            break;
        }
    }

    printf("\nConfiguration: p=%.2f, t1=%.2f, t3=%.2f\n", p, t1, t3);
    printf("Dimensions: rows=%d, cols=%d\n\n", rows, cols);

    //MATRIX ALOCATION
    float (*grid)[cols] = malloc(sizeof(float[rows][cols])); //current matrix
    float (*next_grid)[cols] = malloc(sizeof(float[rows][cols])); //matrix at the next time point
    int (*type)[cols] = malloc(sizeof(int[rows][cols])); //matrix with the type of each cell

    if (!grid || !next_grid || !type) {
        printf("Error allocating memory\n");
        return -1;
    }

    //=================DEFAULT INITIALIZATION==============
    double start_init = omp_get_wtime(); //We start the timer to then calculate how long the measurement took
    // Creates 5 threads, takes the two for loops from below the directive and combines them into one
    // Gives each thread a fixed number of iterations: (rows x cols) / number of threads (5)
    #pragma omp parallel for collapse(2) num_threads(5) schedule(static)

    for (int i = 0; i < rows; i++)
        for (int j = 0; j < cols; j++) {
            grid[i][j] = t3; // do they all start with ambient temperature???
            type[i][j] = TYPE_NORMAL; // most are normal, initially we do them all
            next_grid[i][j] = t3; // we also initialize the helper matrix
        }
    double end_init = omp_get_wtime(); //we stop the measurement
    printf("\nMatrix initialization took: %f seconds\n", end_init-start_init);

    //reading specific cells (c1, c2, c3)
    int count, r, c;
    while (fgets(line, sizeof(line), file)) {
        if (line[0] == '#' || line[0] == '\n') continue;

        if (strncmp(line, "c1=", 3) == 0) {
            sscanf(line, "c1=%d", &count);
            for (int i = 0; i < count; i++) {
                fscanf(file, "%d %d", &r, &c);
                type[r-1][c-1] = TYPE_SOURCE;
                grid[r-1][c-1] = t1;
            }
        }
        else if (strncmp(line, "c2=", 3) == 0) {
            sscanf(line, "c2=%d", &count);
            for (int i = 0; i < count; i++) {
                fscanf(file, "%d %d", &r, &c);
                type[r-1][c-1] = TYPE_BLOCKED;
                grid[r-1][c-1] = -1.0; //the temperature doesn't matter here.
            }
        }
        else if (strncmp(line, "c3=", 3) == 0) {
            sscanf(line, "c3=%d", &count);
            for (int i = 0; i < count; i++) {
                fscanf(file, "%d %d", &r, &c);
                type[r-1][c-1] = TYPE_BOUNDARY;
                grid[r-1][c-1] = t3;
            }
        }
    }

    fclose(file);

    printf("Initialization completed successfully\n\n");
    printf("Matrix grid:\n");

    for (int i = 0; i <rows; i++) {
        for (int j=0; j<cols; j++) {
            printf("%.2f\t", grid[i][j]);
        }
        printf("\n");
    }

    printf("\nMatrix type:\n");

    for (int i = 0; i <rows; i++) {
        for (int j=0; j<cols; j++) {
            printf("%d\t", type[i][j]);
        }
        printf("\n");
    }




    // we set the number of steps for the simulation
    int total_steps = 500;

    // We open a large parallel region that includes all time steps:
    #pragma omp parallel default(none) shared(grid, next_grid, type, rows, cols, p, total_steps)
    {
        for (int step = 0; step < total_steps; step++) {

        //we save current state, but these will be done BY ONLY ONE THREAD!
        #pragma omp single
            {
                save_to_file(step, grid);
                //printf("File out-%03d.txt was generated\n", step);
            } // <-- IMPLIED BARRIER HERE! The other threads are waiting for the file to be written.

        //we calculate the matrix cells in parallel at the next time step, HERE ALL THREADS WORK
        #pragma omp for schedule(static) collapse(2) // We open a section that will be executed by the number of threads the system has, where each thread will receive an equal number of iterations - schedule(static).
        for (int i = 0; i < rows; i++) {
            for (int j = 0; j < cols; j++) {

                //source or boundary cells remain the same
                if (type[i][j] == TYPE_SOURCE || type[i][j] == TYPE_BOUNDARY || type[i][j] == TYPE_BLOCKED) {
                    next_grid[i][j] = grid[i][j];
                }
                else {
                    float sum_neighbors = 0.0f;
                    int active_neighbors = 0;

                    //CHECK UP (North: i-1, j)
                    if (i - 1 >= 0) { // We make sure we don't go above the first line
                        if (type[i-1][j] != TYPE_BLOCKED) {
                            sum_neighbors += grid[i-1][j];
                            active_neighbors++;
                        }
                    }

                    //CHECK BELOW (Suth: i+1, j)
                    if (i + 1 < rows) { // We make sure we don't go below the last line
                        if (type[i+1][j] != TYPE_BLOCKED) {
                            sum_neighbors += grid[i+1][j];
                            active_neighbors++;
                        }
                    }

                    //CHECK LEFT (West: i, j-1)
                    if (j - 1 >= 0) { // We make sure we don't go out to the left of the first column
                        if (type[i][j-1] != TYPE_BLOCKED) {
                            sum_neighbors += grid[i][j-1];
                            active_neighbors++;
                        }
                    }

                    //CHECK RIGHT (East: i, j+1)
                    if (j + 1 < cols) { // We make sure we don't go out to the right of the last column
                        if (type[i][j+1] != TYPE_BLOCKED) {
                            sum_neighbors += grid[i][j+1];
                            active_neighbors++;
                        }
                    }

                    // We apply the formula using the neighbors that "survived" the checks :))
                    next_grid[i][j] = (1.0f - active_neighbors * p) * grid[i][j] + p * sum_neighbors;
                }
            }
        } // <----- HERE is an IMPLIED barrier. All threads wait for the calculation to finish before moving to SWAP.

        //after we have calculated the entire next_grid matrix, it becomes the grid matrix for the next step
        // We use 'omp for' again, to have ALL THREADS help with the copying
        #pragma omp for collapse(2) schedule(static)
        for (int i=0; i<rows; i++)
            for (int j=0; j<cols; j++) {
                grid[i][j] = next_grid[i][j]; //SWAP
            }
        // Implicit barrier: the rest of the threads wait for the copy to finish before 'step++'

        }// END of STEP

    }//End of parallel region



    free(grid);
    free(next_grid);
    free(type);

    return 0;

}

//function that saves the matrix from the current step to the file
void save_to_file(int step, float (*grid)[cols]) {
    char filename[100];
    sprintf(filename, "output/out-%03d.txt", step); //we generate the file name: out-000.txt, out-001.txt, etc, files that will be saved in the output folder

    FILE *fout = fopen(filename, "w");
    if (!fout) {
        printf("Error opening file\n");
        return;
    }

    for (int i = 0; i < rows; i++) {
        for (int j = 0; j < cols; j++) {
            fprintf(fout, "%.1f ", grid[i][j]);
        }
        fprintf(fout, "\n");
    }
    fclose(fout);
}
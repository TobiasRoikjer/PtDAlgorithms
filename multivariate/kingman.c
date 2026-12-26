#include "../api/c/ptdalgorithms.h"
#include <stdbool.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <math.h>

void ptd_print_vertex(struct ptd_vertex *vertex);

typedef struct {
    int a;
    int b;
    int count;
} PairFreq;

int compare_freq(const void *p1, const void *p2) {
    const PairFreq *pair1 = (const PairFreq *)p1;
    const PairFreq *pair2 = (const PairFreq *)p2;
    return pair2->count - pair1->count;
}


int main(int argc, char **argv) {
    size_t n = 18;
    float theta = 24.0;
    struct ptd_graph *kingman_graph = ptd_graph_create(n);
    struct ptd_avl_tree *avl_tree = ptd_avl_tree_create(n);
    int *istate = (int *) calloc(kingman_graph->state_length, sizeof(int));
    istate[0] = (int) n;
    ptd_graph_add_edge(kingman_graph->starting_vertex, ptd_vertex_create_state(kingman_graph, istate), 1);

    for (size_t k = 1; k < kingman_graph->vertices_length; k++) {
        struct ptd_vertex *vertex = kingman_graph->vertices[k];
        int *state = (int *) calloc(kingman_graph->state_length, sizeof(int));
        memcpy(state, vertex->state, kingman_graph->state_length * sizeof(int));

        for (size_t i = 0; i < kingman_graph->state_length; ++i) {
            for (size_t j = i; j < kingman_graph->state_length; ++j) {
                double weight;

                if (i == j) {
                    if (state[i] < 2) {
                        continue;
                    }

                    weight = state[i] * (state[i] - 1) / 2;
                } else {
                    if (state[i] < 1 || state[j] < 1) {
                        continue;
                    }

                    weight = state[i] * state[j];
                }

                state[i]--;
                state[j]--;
                state[(i + j + 2) - 1]++;

                struct ptd_vertex *child;
                struct ptd_avl_node *avl_node = ptd_avl_tree_find(avl_tree, state);

                if (avl_node == NULL) {
                    int *child_state = (int *) calloc(kingman_graph->state_length, sizeof(int));

                    memcpy(child_state, state, kingman_graph->state_length * sizeof(int));

                    child = ptd_vertex_create_state(kingman_graph, child_state);

                    ptd_avl_tree_find_or_insert(avl_tree, child_state, child);
                } else {
                    child = (struct ptd_vertex *) avl_node->entry;
                }

                state[i]++;
                state[j]++;
                state[(i + j + 2) - 1]--;

                ptd_graph_add_edge(vertex, child, weight);
            }
        }

        free(state);
    }


    for (int i = 0; i < kingman_graph->vertices_length; ++i) {
        struct ptd_vertex *v = kingman_graph->vertices[i];

        //printf("Vertex %zu: ", i);
        
        //ptd_print_vertex(v);
        //printf(" -> ");

        for (size_t j = 0; j < v->edges_length; ++j) {
            struct ptd_edge *e = v->edges[j];

            //printf("%2.2f ", e->weight);

            //ptd_print_vertex(e->to);
            if (j < v->edges_length - 1) {
                //printf(", ");
            }
        }
        //printf("\n");
    }

    for (size_t i = 1; i < kingman_graph->vertices_length; ++i) {
        struct ptd_vertex *vertex = kingman_graph->vertices[i];
        double rate = theta;

        for (size_t j = 0; j < vertex->edges_length; ++j) {
            rate += vertex->edges[j]->weight;
        }

        for (size_t j = 0; j < vertex->edges_length; ++j) {
            vertex->edges[j]->weight /= rate;
        }
    }

    for (int i = 0; i < kingman_graph->vertices_length; ++i) {
        struct ptd_vertex *v = kingman_graph->vertices[i];

        //printf("Vertex %zu: ", i);
        
        //ptd_print_vertex(v);
       // printf(" -> ");

        for (size_t j = 0; j < v->edges_length; ++j) {
            struct ptd_edge *e = v->edges[j];

            //printf("%2.2f ", e->weight);

            //ptd_print_vertex(e->to);
            if (j < v->edges_length - 1) {
              //  printf(", ");
            }
        }
        //printf("\n");
    }


    int to_find_1;
    int to_find_2;
    int w1, w2;
    int *d1_rewards;
    struct ptd_graph *rtf;

    // 2D is singleton + tripleton
    double *rewards = calloc(kingman_graph->vertices_length * 2, sizeof(double));

    for (size_t i = 0; i < kingman_graph->vertices_length; ++i) {
        struct ptd_vertex *vertex = kingman_graph->vertices[i];

        rewards[i * 2] = vertex->state[0];
        rewards[i * 2 + 1] = vertex->state[1];
    }

    srand(42);
    long double *res;

    int *freq = calloc(1000 * 1000, sizeof(int));
    
    printf("10 random draws: ");
    for (size_t i = 0; i < 10000000; ++i) {
        res = ptd_mdph_random_sample(kingman_graph, rewards, 2);

        if (res[0] < 1000 && res[1] < 1000) {
            freq[(int) res[0] + (int) res[1]*1000]++;
        }

        if (i < 10) {
            printf("(%d, %d), ", (int) res[0], (int) res[1]);
        }

        free(res);
    }
    printf("\n");

    PairFreq *pair_freq = calloc(1000 * 1000, sizeof(PairFreq));

    for (int i = 0; i < 1000*1000; ++i) {
        pair_freq[i].a = i % 1000;
        pair_freq[i].b = i / 1000;
        pair_freq[i].count = freq[i];
    }

    qsort(pair_freq, 1000*1000, sizeof(PairFreq), compare_freq);
    printf("Top 5 frequencies:\n");
    for (int i = 0; i < 5; ++i) {
        printf(" (%d, %d): %d (P=%f)\n", pair_freq[i].a, pair_freq[i].b, pair_freq[i].count, (double) pair_freq[i].count / 10000000);
    }

    to_find_1 = pair_freq[0].a;
    to_find_2 = pair_freq[0].b;

    printf("Rare frequencies examples:\n");
    int f = 0;
    for (int i = 0; i < 1000*1000 & f < 5; ++i) {
        if ((double) pair_freq[i].count / 10000000 > 0.000001) {
            continue;
        }
        f++;
        printf(" (%d, %d): %d (P=%.10f of %i draws)\n", pair_freq[i].a, pair_freq[i].b, pair_freq[i].count, (double) pair_freq[i].count / 10000000, 10000000);

        //to_find_1 = pair_freq[i].a;
        //to_find_2 = pair_freq[i].b;
        i+=99;
    }

    printf("Finding probability of pair: (%d, %d)\n", to_find_1, to_find_2);


        {
            int edges = 0;
            for (size_t i = 0; i < kingman_graph->vertices_length; i++) {
                edges += kingman_graph->vertices[i]->edges_length;
            }
        printf("Kingman vertex, edges: %d, %d\n", kingman_graph->vertices_length, edges);
        }


    int pairs[][2] = {{0,1}, {1,2}, {2,3}, {3,5}, {5,7}, {7,11}, {11, 13}, {13, 17}, {17, 19}, {19, 23}, {23, 29}, {29, 31}, 
    {5,23}, {7,19}, {11,17}, {13,29}, {17,31}, {19,23}, {23,29}, {29,31}, {31,37}, {37,41}, {41,43}, {43,47}, 
    {47,53}, {53,59}, {59,61}, {61,67}, {67,71}, {71,73}, {73,79}, {79,83}, {83,89}, {89,97}, 
    {1, 1000}};

    for (size_t i = 0; i < sizeof(pairs) / sizeof(pairs[0]); ++i) {
        int p1 = pairs[i][0];
        int p2 = pairs[i][1];
        w1 = p1;
        w2 = p2;

        printf("%d, %d, ", p1, p2);

        d1_rewards = calloc(kingman_graph->vertices_length, sizeof(int));

        for (size_t i = 0; i < kingman_graph->vertices_length; ++i) {
            struct ptd_vertex *vertex = kingman_graph->vertices[i];

            d1_rewards[i] = w1 * vertex->state[0] + w2 * vertex->state[1];
        }

        rtf = ptd_clone_graph(kingman_graph, NULL).graph;

        rtf = ptd_graph_dph_reward_transform(rtf, d1_rewards);

        struct ptd_dph_probability_distribution_context *context =
                ptd_dph_probability_distribution_context_create(rtf);
        
        {
            int edges = 0;
            for (size_t i = 0; i < rtf->vertices_length; i++) {
                edges += rtf->vertices[i]->edges_length;
            }
        printf("%d, %d, ", rtf->vertices_length, edges);
        }
        fflush(stdout);

        ptd_dph_probability_distribution_step(context, w1 * to_find_1 + w2 * to_find_2);
        
        printf("%.10f\n", context->pmf);
        ptd_dph_probability_distribution_context_destroy(context);

        free(d1_rewards);
        ptd_graph_destroy(rtf);
    }

    printf("\n");

    return 0;
}

void ptd_print_vertex(struct ptd_vertex *vertex) {
    printf("[");
    for (size_t i = 0; i < vertex->graph->state_length; ++i) {
        printf("%d", vertex->state[i]);

        if (i < vertex->graph->state_length - 1) {
            printf(", ");
        }
    }
    printf("]");
}
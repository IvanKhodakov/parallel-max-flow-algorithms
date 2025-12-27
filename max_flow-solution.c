// #define DEBUG
#define BOOL char
#define TRUE 1
#define FALSE 0
#include "utils.c"


void max_flow_edmonds_karp_seq(char *graph_file_name, int*flow_value){
  /** Check we have indeed one proc only */
  int size = 0;
  MPI_Comm_size(MPI_COMM_WORLD, &size);

  if (size > 1) {
    printf("sequential algorithm called on %d procs instead of 1 only\n",size);
    MPI_Abort(MPI_COMM_WORLD, 1);
  }

  /** Get the graph */
  int N, M, s, t;
  int *in_adj, *in_w, *in_adj_beg, *out_adj, *out_w, *out_adj_beg;
  int in_adj_size, out_adj_size;
  parse_graph(graph_file_name, &N, &M, &s, &t, &out_adj, &out_w, &out_adj_beg, &in_adj, &in_w, &in_adj_beg, &in_adj_size, &out_adj_size);



  ///* CODE HERE *///
  *flow_value = 0;
  int *flow = malloc(in_adj_size * sizeof(int));
  for (int i = 0; i < in_adj_size; i++) {
    flow[i] = 0;
  }
  int *depth = malloc(N * sizeof(int));
  int *prev = malloc(N * sizeof(int));
  int *w_parent = malloc(N * sizeof(int));
  int has_augm_path = 1;
  while (has_augm_path > 0)
  {

    for (int i = 0; i < N; i++)
    {
      prev[i] = -1;
      depth[i] = -1;
      w_parent[i] = -1;
    }
    prev[s] = s;
    depth[s] = 0;
    has_augm_path = 0;
    int new= 1;
    //BFS
    while (new > 0) {
      new = 0;
      for (int i = 0; i < N; i++)
      {
        for (int j = in_adj_beg[i]; j < in_adj_beg[i + 1]; j++)
        {

          if (depth[in_adj[j]] != -1)
          {
            int res = in_w[j] - flow[j];
            if (res>0 && (depth[i] == -1 || (depth[in_adj[j]] +1 < depth[i]))) {
              depth[i] = depth[in_adj[j]] + 1;
              prev[i] = in_adj[j];
              w_parent[i] = res;
              new = 1;
            }
          }
        }

        for (int j = in_adj_beg[i]; j < in_adj_beg[i + 1]; j++) {
          if (depth[i] != -1) {
            int res = flow[j];
            if (res>0 && (depth[in_adj[j]] == -1 || (depth[i] +1 < depth[in_adj[j]]))) {
              depth[in_adj[j]] = depth[i] + 1;
              prev[in_adj[j]] = i;
              w_parent[in_adj[j]] = res;
              new = 1;
            }
          }
        }
      }
    }
    // compute min flow of the residual path
    if (prev[t] != -1) {
      has_augm_path = 1;
      int previ = t;
      int min_flow = INT_MAX;
      while (previ != s) {
        min_flow = MIN(min_flow, w_parent[previ]);
        previ = prev[previ];
      }
      // update flow values along the path
      previ = t;
      while (previ != s) {
        for (int j = in_adj_beg[previ]; j < in_adj_beg[previ + 1]; j++) {
          if (in_adj[j] == prev[previ]) {
            flow[j] += min_flow;
          }
        }

        for (int j = in_adj_beg[prev[previ]]; j < in_adj_beg[prev[previ] + 1]; j++) {
          if (in_adj[j] == previ) {
            flow[j] -= min_flow;
            break;
          }
        }
        previ = prev[previ];
      }
    }
  }
  free(depth);
  free(prev);
  free(w_parent);

  for (int j = in_adj_beg[t]; j < in_adj_beg[t + 1]; j++)
  {
      *flow_value += flow[j];
  }

  free(flow);
  free_graph(&out_adj, &out_adj_beg, &in_adj, &in_adj_beg);

  return ;
}


                                                                                                               
void max_flow_edmonds_karp_par(char *graph_file_name, int*flow_value){
  int size, rank;
  MPI_Comm_size(MPI_COMM_WORLD, &size);
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);

  /** Get the graph */
  int N, M, s, t;
  int *in_adj, *in_w, *in_adj_beg, *out_adj, *out_w, *out_adj_beg;
  int in_adj_size, out_adj_size;
  parse_graph(graph_file_name, &N, &M, &s, &t, &out_adj, &out_w, &out_adj_beg, &in_adj, &in_w, &in_adj_beg, &in_adj_size, &out_adj_size);

  ///* CODE HERE *///
  int nbNodes = nb_local_vertices(N);
  int* recvcount = malloc(size * sizeof(int));
  int* displs = malloc(size * sizeof(int));
  initialize_lists(recvcount, displs, N, size);
  *flow_value = 0;
  int *flow = malloc(in_adj_size * sizeof(int));
  for (int i = 0; i < in_adj_size; i++) {
    flow[i] = 0;
  }
  
  int has_augm_path = 1;
  int *depth = malloc(N * sizeof(int));
  int *prev = malloc(N * sizeof(int));
  int *w_parent = malloc(N * sizeof(int));
     

  #ifdef DEBUG
    if (rank == 0) {
      printf("[%d] N=%d P=%d N/P=%d nbNodes=%d\n", rank, N, size, nbNodesperProc, nbNodes);
      for (int i = 0; i < size; i++) {
          printf("[%d] displ[%d]=%d , ", rank, i, displs[i]);
          printf("[%d] recvcount[%d]=%d , ", rank, i, recvcount[i]);
          printf("\n");
      }
    }
#endif



  while (has_augm_path > 0)
  {

    for (int i = 0; i < N; i++)
    {
      prev[i] = -1;
      depth[i] = -1;
      w_parent[i] = -1;
    }
    prev[s] = s;
    depth[s] = 0;
    has_augm_path = 0;
    int new= 1;
    int u =0;
    // BFS
    while (new > 0) {
      u=u+1;
      new = 0;
      for (int i = 0; i < nbNodes; i++) {
        int global_i = global_of_local_index(i, N);

        for (int j = in_adj_beg[i]; j < in_adj_beg[i + 1]; j++) {
          if (depth[in_adj[j]] != -1) {
            int res = in_w[j] - flow[j];
            if (res>0 && (depth[global_i] == -1 || (depth[in_adj[j]] +1 < depth[global_i]))) {
              depth[global_i] = depth[in_adj[j]] + 1;
              prev[global_i] = in_adj[j];
              w_parent[global_i] = res;
              new = 1;
            }
          }
        }
        for (int j = in_adj_beg[i]; j < in_adj_beg[i + 1]; j++) {
          if (depth[global_i] != -1) {
            int res = flow[j];
            if (res>0 && (depth[in_adj[j]] == -1 || (depth[global_i] +1 < depth[in_adj[j]]))) {
              depth[in_adj[j]] = depth[global_i] + 1;
              prev[in_adj[j]] = global_i;
              w_parent[in_adj[j]] = res;
              new = 1;
            }
          }
        }

      }
      // Update global depths, parents, and residual capacities, and the need to go for a new loop
      MPI_Allreduce(&new, &new, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
      MPI_Allgatherv(MPI_IN_PLACE, 0, MPI_DATATYPE_NULL, w_parent, recvcount, displs,
          MPI_INT, MPI_COMM_WORLD);
      MPI_Allgatherv(MPI_IN_PLACE, 0, MPI_DATATYPE_NULL, prev, recvcount, displs,
          MPI_INT, MPI_COMM_WORLD);
      MPI_Allgatherv(MPI_IN_PLACE, 0, MPI_DATATYPE_NULL, depth, recvcount, displs,
          MPI_INT, MPI_COMM_WORLD);
    }

    // compute min flow of the residual path
    if (prev[t] != -1) {
      has_augm_path = 1;
      int previ = t;
      int min_flow = INT_MAX;
      while (previ != s) {
        min_flow = MIN(min_flow, w_parent[previ]);
        previ = prev[previ];
      }
      // update flow values along the path
      previ = t;
      while (previ != s) {
        if (proc_of_vertex(previ, N) == rank) {
          int local_vertex = local_of_global_index(previ, N);
          for (int j = in_adj_beg[local_vertex]; j < in_adj_beg[local_vertex + 1]; j++) {
            if (in_adj[j] == prev[previ]) {
              flow[j] += min_flow;
              break;
            }
          }
        }
        if (proc_of_vertex(prev[previ], N) == rank) {
          int local_vertex = local_of_global_index(prev[previ], N);
          for (int j = in_adj_beg[local_vertex]; j < in_adj_beg[local_vertex + 1]; j++) {
            if (in_adj[j] == previ) {
              flow[j] -= min_flow;
              break;
            }
          }
        }
        previ = prev[previ];

      }
    }
  }
  if (proc_of_vertex(t, N) == rank) {
    int local_t = local_of_global_index(t, N);
    for (int j = in_adj_beg[local_t]; j < in_adj_beg[local_t + 1]; j++)
    { 
        *flow_value += flow[j];
    }
  }
  MPI_Bcast(flow_value, 1, MPI_INT, proc_of_vertex(t, N), MPI_COMM_WORLD);

  free(recvcount);
  free(displs);
  free(flow);
  free(depth);
  free(prev);
  free(w_parent);
  free_graph(&out_adj, &out_adj_beg, &in_adj, &in_adj_beg);

  return;
}

void max_flow_dinic_seq(char *graph_file_name, int *flow_value){
  /** Check we have indeed one proc only */
  int size = 0;
  MPI_Comm_size(MPI_COMM_WORLD, &size);

  if (size > 1) {
    printf("sequential algorithm called on %d procs instead of 1 only\n",size);
    MPI_Abort(MPI_COMM_WORLD, 1);
  }

  /** Get the graph */
  int N, M, s, t;
  int *in_adj, *in_w, *in_adj_beg, *out_adj, *out_w, *out_adj_beg;
  int in_adj_size, out_adj_size;
  parse_graph(graph_file_name, &N, &M, &s, &t, &out_adj, &out_w, &out_adj_beg, &in_adj, &in_w, &in_adj_beg, &in_adj_size, &out_adj_size);


  ///* CODE HERE *///
  *flow_value = 0;
  int *flow = malloc(in_adj_size * sizeof(int));
  for (int i = 0; i < in_adj_size; i++) {
    flow[i] = 0;
  }
  int *depth = malloc(N * sizeof(int));
  int *prev = malloc(N * sizeof(int));
  BOOL *saturated = malloc(N * sizeof(BOOL));
  int * min_w = malloc(N * sizeof(int));
  int has_augm_path = 1;

  while (has_augm_path > 0)
  {

    for (int i = 0; i < N; i++)
    {
      prev[i] = -1;
      depth[i] = -1;
    }
    prev[s] = s;
    depth[s] = 0;
    has_augm_path = 0;
    int new= 1;
    // BFS
    while (new > 0) {
      new = 0;
      for (int i = 0; i < N; i++)
      {
        for (int j = in_adj_beg[i]; j < in_adj_beg[i + 1]; j++)
        {

          if (depth[in_adj[j]] != -1)
          {
            int res = in_w[j] - flow[j];
            if (res>0 && (depth[i] == -1 || (depth[in_adj[j]] +1 < depth[i]))) {
              depth[i] = depth[in_adj[j]] + 1;
              new = 1;
            }
          }
        }

        for (int j = in_adj_beg[i]; j < in_adj_beg[i + 1]; j++) {
          if (depth[i] != -1) {
            int res = flow[j];
            if (res>0 && (depth[in_adj[j]] == -1 || (depth[i] +1 < depth[in_adj[j]]))) {
              depth[in_adj[j]] = depth[i] + 1;
              new = 1;
            }
          }
        }
      }
    }

    if (depth[t] != -1) {
      int u = s;
      int c = INT_MAX;
      has_augm_path = 1;
      for (int i=0; i<N; i++) {
        saturated[i] = FALSE;
        min_w[i] = INT_MAX;
      }
      //DFS until no augmenting paths are found
      while (TRUE) {

        BOOL is_saturated = TRUE;
        BOOL target_reached = FALSE;

        one_step_dfs(&is_saturated, &target_reached,
                      in_adj, in_adj_beg, out_adj, out_adj_beg,
                      in_w, out_w, flow, saturated,
                      depth, prev, min_w, &u, &c,t);

        if (is_saturated) {
          saturated[u] = TRUE;
          u = prev[u];
          c = min_w[u];
        }
        if (target_reached) {
          while (u!=s) {
            for (int j = in_adj_beg[u]; j < in_adj_beg[u + 1]; j++) {
              if (in_adj[j] == prev[u]) {
                flow[j] += c;
                break;
              }
            }

            for (int j = in_adj_beg[prev[u]]; j < in_adj_beg[prev[u] + 1]; j++) {
              if (in_adj[j] == u) {
                flow[j] -= c;
                break;
              }
            }
            u = prev[u];
          }
        }
        if (u == s && saturated[u]) {
            break;
        }
      }
    }
  }
  free(saturated);
  free(depth);
  free(prev);

  for (int j = in_adj_beg[t]; j < in_adj_beg[t + 1]; j++)
  {
      *flow_value += flow[j];
  }
  free(flow);
  free_graph(&out_adj, &out_adj_beg, &in_adj, &in_adj_beg);

  return;
}

void max_flow_dinic_par(char *graph_file_name, int*flow_value){
  int size, rank;
  MPI_Comm_size(MPI_COMM_WORLD, &size);
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);

  /** Get the graph */
  int N, M, s, t;
  int *in_adj, *in_w, *in_adj_beg, *out_adj, *out_w, *out_adj_beg;
  int in_adj_size, out_adj_size;
  parse_graph(graph_file_name, &N, &M, &s, &t, &out_adj, &out_w, &out_adj_beg, &in_adj, &in_w, &in_adj_beg, &in_adj_size, &out_adj_size);

  ///* CODE HERE *///
//   int nbNodes = nb_local_vertices(N);
//   int nbNodesperProc = N / size;
//   int* recvcount = malloc(size * sizeof(int));
//   int* displs = malloc(size * sizeof(int));
//   initialize_lists(recvcount, displs, N, size);
//   *flow_value = 0;
//   int* in_flow = malloc(in_adj_size * sizeof(int));
//   int* out_flow = malloc(out_adj_size * sizeof(int));
//   for (int i = 0; i < in_adj_size; i++) {
//     in_flow[i] = 0;
//     out_flow[i] = 0;
//   }
  
//   int has_augm_path = 1;
//   int *depth = malloc(N * sizeof(int));
//   BOOL *saturated = malloc(N * sizeof(BOOL));

//   int * in_min_w = malloc(N * sizeof(int));   
//   int * out_min_w = malloc(N * sizeof(int));     
  
//   int *in_prev = malloc(in_adj_size * sizeof(int));
//   int *out_prev = malloc(out_adj_size * sizeof(int));

//   BOOL* in_locked_edges = malloc(in_adj_size * sizeof(BOOL));
//   BOOL* out_locked_edges = malloc(out_adj_size * sizeof(BOOL));
//   BOOL* activate = malloc(N*sizeof(BOOL));

//   int* token = malloc(2*sizeof(int));

// #ifdef DEBUG
//     if (rank == 0) {
//       printf("[%d] N=%d P=%d N/P=%d nbNodes=%d\n", rank, N, size, nbNodesperProc, nbNodes);
//       for (int i = 0; i < size; i++) {
//           printf("[%d] displ[%d]=%d , ", rank, i, displs[i]);
//           printf("[%d] recvcount[%d]=%d , ", rank, i, recvcount[i]);
//           printf("\n");
//       }
//     }
// #endif


  // while (has_augm_path > 0)
  // {

  //   for (int i = 0; i < N; i++)
  //   {
  //     in_prev[i] = -1;
  //     out_prev[i] = -1;
  //     depth[i] = -1;
  //   }
  //   prev[s] = s;
  //   depth[s] = 0;
  //   has_augm_path = 0;
  //   int new= 1;
  //   int u =0;
  //   while (new > 0) {
  //     u=u+1;
  //     new = 0;
  //     for (int i = 0; i < nbNodes; i++) {
  //       int global_i = global_of_local_index(i, N);

  //       for (int j = in_adj_beg[i]; j < in_adj_beg[i + 1]; j++) {
  //         if (depth[in_adj[j]] != -1) {
  //           int res = in_w[j] - flow[j];
  //           if (res>0 && (depth[global_i] == -1 || (depth[in_adj[j]] +1 < depth[global_i]))) {
  //             depth[global_i] = depth[in_adj[j]] + 1;
  //             new = 1;
  //           }
  //         }
  //       }
  //       for (int j = in_adj_beg[i]; j < in_adj_beg[i + 1]; j++) {
  //         if (depth[global_i] != -1) {
  //           int res = flow[j];
  //           if (res>0 && (depth[in_adj[j]] == -1 || (depth[global_i] +1 < depth[in_adj[j]]))) {
  //             depth[in_adj[j]] = depth[global_i] + 1;
  //             new = 1;
  //           }
  //         }
  //       }

  //     }
  //     MPI_Allreduce(&new, &new, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
  //     MPI_Allgatherv(MPI_IN_PLACE, 0, MPI_DATATYPE_NULL, depth, recvcount, displs,
  //         MPI_INT, MPI_COMM_WORLD);
  //   }

  //   if (depth[t] != -1) {
  //     int u = -1;
  //     if (rank==proc_of_vertex(s,N)) {
  //       u=s;
  //     }
  //     else {
  //       MPI_Recv(&token, 1, MPI_INT, MPI_ANY_SOURCE,0, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
  //     }
  //     has_augm_path = 1;
  //     for (int i=0; i<N; i++) {
  //       saturated[i] = FALSE;
  //     }
  //     for (int i=0; i<in_adj_size; i++) {
  //       in_locked_edges[i] = FALSE;
  //       in_min_w[i] = INT_MAX;
  //       in_prev[i] = -1;
  //     }

  //     for (int i=0; i<out_adj_size; i++) {
  //       out_locked_edges[i] = FALSE;
  //       out_min_w[i] = INT_MAX;
  //       out_prev[i] = -1;
  //     }

  //     while (TRUE) {
  //       MPI_Status status;
  //       int* buffer = malloc(N*sizeof(int))
  //       MPI_Recv(buffer, N, MPI_INT, MPI_ANY_SOURCE,tag, MPI_COMM_WORLD, MPI_STATUS_IGNORE);


  //       if (status.MPI_TAG == 0){

  //       }



  //       BOOL is_saturated = TRUE;
  //       BOOL target_reached = FALSE;
        
  //       if (u!=-1) {
  //         one_step_dfs(&is_saturated, &target_reached,
  //                     in_adj, in_adj_beg, out_adj, out_adj_beg,
  //                     in_w, out_w, flow, saturated,
  //                     depth, prev, min_w, &u, &c,t);
  //       }

  //       if (is_saturated) {
  //         saturated[u] = TRUE;
  //         u = prev[u];
  //       }
  //       if (target_reached) {
  //         while (u!=s) {
  //           for (int j = in_adj_beg[u]; j < in_adj_beg[u + 1]; j++) {
  //             if (in_adj[j] == prev[u]) {
  //               flow[j] += c;
  //               break;
  //             }
  //           }

  //           for (int j = in_adj_beg[prev[u]]; j < in_adj_beg[prev[u] + 1]; j++) {
  //             if (in_adj[j] == u) {
  //               flow[j] -= c;
  //               break;
  //             }
  //           }
  //           u = prev[u];
  //         }
  //       }
  //       if (u == s && saturated[u]) {
  //           break;
  //       }
  //     }
  //   }
  // }
  // free(saturated);
  // free(depth);
  // free(in_min_w);
  // free(out_min_w);
  // free(in_prev);
  // free(out_prev);
  // free(in_locked_edges);
  // free(out_locked_edges);
  // free(in_flow);
  // free(out_flow);
  // for (int j = in_adj_beg[t]; j < in_adj_beg[t + 1]; j++)
  // {
  //     *flow_value += flow[j];
  // }

  free_graph(&out_adj, &out_adj_beg, &in_adj, &in_adj_beg);

  return;
}

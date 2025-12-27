void initialize_lists(int* recvcount, int* displs, int N, int size){



  for (int i = 0; i < size; i++)
  {
      recvcount[i] = (i < N % size) ? ((N / size) + 1) : (N / size);
  }

  displs[0] = 0;
  for (int i = 1; i < size; i++)
  {
      displs[i] = displs[i - 1] + recvcount[i-1];
  }
}

int find_edge_index(int* in_adj, int* in_adj_beg, int from, int to){
    for (int j = in_adj_beg[to]; j < in_adj_beg[to + 1]; j++) {
        if (in_adj[j] == from) {
            return j;
        }
    }
    return -1; // Edge not found
}

void one_step_dfs(BOOL* is_saturated, BOOL* target_reached,
                  int* in_adj, int* in_adj_beg, int* out_adj, int* out_adj_beg,
                  int* in_w, int* out_w, int* flow, BOOL *saturated,
                  int* depth, int* prev, int* min_w, int* u, int* c,int t) {

  BOOL found_successor = FALSE;

  for (int j = out_adj_beg[*u];j<out_adj_beg[*u+1];j++) {
    int index = find_edge_index(in_adj, in_adj_beg, *u, out_adj[j]);
    int res = out_w[j] - flow[index];

    if ((!saturated[out_adj[j]])&&(res>0)) {
      if (depth[out_adj[j]]==depth[*u]+1) {
        if (out_adj[j]==t) {
          *target_reached = TRUE;
        }
        *c = MIN(res, min_w[*u]);
        min_w[out_adj[j]] = *c;
        *is_saturated = FALSE;
        prev[out_adj[j]] = *u;
        *u = out_adj[j];
        found_successor = TRUE;
        break;
      }
    }
  }
  if (!found_successor) {
    for (int j = in_adj_beg[*u];j<in_adj_beg[*u+1];j++) {
      int res = flow[j];
      if ((!saturated[in_adj[j]])&&(res>0)) {

        if (depth[in_adj[j]]==depth[*u]+1) {
          *c = MIN(res, min_w[*u]);
          min_w[in_adj[j]] = *c;
          *is_saturated = FALSE;
          prev[in_adj[j]] = *u;
          *u = in_adj[j];
          break;
        }
      }
    }
  }
  return;
}
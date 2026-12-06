#include "floyd.hpp"
#include <cmath>
#include <valarray>
#include <chrono>
#include "common.hpp"
#include <thread>

// Requirement 1: parallel Floyd with one-to-all broadcasts
// (Section 10.4.2, 2-D block mapping, Algorithm 10.4, Figures 10.7 and 10.8).
// See include/floyd.hpp for the exact contract.
//
// TODO(student): the whole parallel algorithm. Questions to settle first:
//   * Partition: the book uses a sqrt(p) x sqrt(p) grid of blocks. What do you
//     do for p = 2, 6, 8, 12, which are not squares (an r x c grid? 1-D rows?)
//     Whatever you choose, explain it and its cost in the report.
//   * Distribution: rank 0 holds the n x n matrix. How does each process get
//     its block when n is not a multiple of the grid size, or n < p?
//     (A 2-D block is not contiguous in a row-major matrix.)
//   * Iteration k: which process holds row k and which holds column k of your
//     block? Over which group of processes is each broadcast, and who is the
//     root? (MPI_Comm_split gives you a communicator per grid row / column.)
//   * Can you update your block in place while row k and column k are being
//     used? (What is d[k][k]?)
//   * Collection: how does rank 0 put the blocks back in the right place?
// The stub leaves d unchanged, so bin/broadcast reports ok=0.



int idx_flat(int n, int x, int y) {
    return (y * n) + x;
}




struct PBlock {

    PBlock(std::vector<int> flat_vec, int number_rows, int number_cols, int offset_rows, int offset_cols) {
        vec = flat_vec;
        n_rows = number_rows;
        n_cols = number_cols;

        k_off_row = offset_rows;
        k_off_col = offset_cols;
    }

    PBlock(int number_rows, int number_cols, int offset_rows, int offset_cols) {
        vec.resize(number_rows * number_cols, 0);
        n_rows = number_rows;
        n_cols = number_cols;

        k_off_row = offset_rows;
        k_off_col = offset_cols;
    }

    int n_rows = 0;
    int n_cols = 0;

    int k_off_row;
    int k_off_col;

    std::vector<int> vec;

    std::vector<int> get_row(int row_idx) {
        std::vector<int> row;

        for (int i = 0; i < n_cols; i++) {
            row.push_back(get(row_idx, i));
        }
        return row;
    }

    std::vector<int> get_col(int col_idx) {
        std::vector<int> column;

        for (int i = 0; i < n_rows; i++) {
            column.push_back(get(i, col_idx));
        }
        return column;
    }

    void set_row(int row_idx, std::vector<int> row_data) {
        for (int i = 0; i < n_cols; i++) {
            set(row_idx, i, row_data[i]);
        }
    }

    void set_col(int col_idx, std::vector<int> col_data) {
        for (int i = 0; i < n_rows; i++) {
            set(i, col_idx, col_data[i]);
        }
    }


    void set_subblock(PBlock in_block) {
        for (int row_idx = 0; row_idx < in_block.n_rows; row_idx++) {
            for (int col_idx = 0; col_idx < in_block.n_cols; col_idx++) {

                set_k(in_block.k_off_row + row_idx, in_block.k_off_col + col_idx, in_block.get(row_idx,col_idx));

            }
        }
    }

    PBlock get_subblock(int block_n_rows, int block_n_cols, int block_k_off_row, int block_k_off_col) {
        PBlock block = PBlock(block_n_rows, block_n_cols, block_k_off_row, block_k_off_col);

        for (int i = 0; i < block_n_rows; i++) {
            for (int j = 0; j < block_n_cols; j++) {
                block.set(i, j, get_k(block_k_off_row + i, block_k_off_col + j));
            }
        }

        return block;
    }

    bool  get_kth_row(int k_row_idx, std::vector<int>& out_vec) {

        if (k_row_idx < k_off_row) return false;
        if (k_row_idx >= k_off_row + n_cols) return false;
        out_vec = get_row(k_row_idx - k_off_row);
        return true;
    }

    bool get_kth_col(int k_col_idx, std::vector<int>& out_vec) {

        if (k_col_idx < k_off_col) return false;
        if (k_col_idx >= k_off_col + n_rows) return false;
        out_vec = get_col(k_col_idx - k_off_col);
        return true;
    }



    int get(int row_idx, int col_idx) {
        return vec[(row_idx * n_cols )+ col_idx];
    }

    void set(int row_idx, int col_idx, int val) {
        vec[(row_idx * n_cols )+ col_idx] = val;
    }

    void set_k(int k_row_idx, int k_col_idx, int val) {
        int row_idx = k_row_idx - k_off_row;
        int col_idx = k_col_idx - k_off_col;
        set(row_idx, col_idx, val);
    }

    int get_k(int k_row_idx, int k_col_idx) {
        int row_idx = k_row_idx - k_off_row;
        int col_idx = k_col_idx - k_off_col;
        return get(row_idx, col_idx);
    }


};

void print_vec(std::vector<int>& v, int dim = 0, int block_dim = 0) {
    std::string str = "[";
    int i = 0;
    int j = 0;


    for (int val : v) {
        if (dim != 0 && i%dim == 0) {
            str.append("\n");
            if (block_dim != 0 && j%block_dim == 0)
                str.append("\n");
            j++;
        }

        i++;

        if (val == INF) str.append("II").append(", ");
        else str.append(std::to_string(val)).append(", ");
        if (val < 10) str.append(" ");

        if (block_dim != 0 && i%block_dim == 0) str.append("  ");

    }
    str.append("]");
    // std::cout << str << std::endl;


}



int sample_flat(std::vector<int>& d, int n, int x, int y) {

    return d[idx_flat(n, x, y)];

}



std::vector<int> get_pblock_row(const std::vector<int>& d, size_t num_rows, size_t num_cols, size_t target_row) {
    std::vector<int> row;
    row.reserve(num_rows);

    for (int i = 0; i < num_cols; i++) {
        int offset = num_cols * target_row;
        row.push_back(d[i + offset]);
    }

    return row;
}

bool get_pblock_idx(int p_idx, int k, int block_dim, int& out_idx) {
    out_idx = -1;
    int n_idx = p_idx * block_dim;
    if (k < n_idx) return false;
    if (k >= p_idx + block_dim) return false;
    n_idx = (p_idx * block_dim) - k;
    return true;
}



void broadcast_floyd(std::vector<int>& d, int n, MPI_Comm comm) {
    int npes;
    int myrank;

    bool pad_even = false;
    if (n % 2 != 0) pad_even = true;
    n += int(pad_even);

    MPI_Comm_size(comm, &npes);
    MPI_Comm_rank(comm, &myrank);

    int npes_dim = sqrt(npes);
    int block_dim = n / npes_dim;

    print_vec(d, n, block_dim);


    int p_row = myrank / npes_dim;
    int p_col = myrank % npes_dim;


    // std::cout << "n: " << n << std::endl;
    // std::cout << "npes_dim : " << npes_dim << std::endl;
    // std::cout << "block_dim: " << block_dim << std::endl;

    std::vector<int> init_arr;
    init_arr.resize(n*n, INF);
    PBlock D = PBlock(init_arr, n, n, 0, 0);
    for (int i = 0; i < n; i++) {
        D.set(i,i,0);
    }


    if (myrank == 0) {
        if (!pad_even)
            D.vec = d;
        else {
            PBlock DUnpadded = PBlock(d, n-1, n-1, 0, 0);
            D.set_subblock(DUnpadded);
        }
    }
    else D.vec.resize(n*n, INF);

    //std::cout << "D size: " << D.vec.size() << std::endl;
    //
    // if (myrank == 0) {
    //     for (int i = 1; i < npes; i++) {
    //         int send_row = i / npes_dim;
    //         int send_col = i % npes_dim;
    //
    //         PBlock sub_block = D.get_subblock(block_dim, block_dim, send_row * block_dim, send_col*block_dim);
    //         MPI_Send(sub_block.vec.data(), block_dim*block_dim, MPI_INT, i, 0, comm);
    //     }
    //
    // }
    // else {
    //     PBlock recv_block = PBlock(block_dim, block_dim, p_row*block_dim, p_col*block_dim);
    //     MPI_Recv(recv_block.vec.data(), block_dim*block_dim, MPI_INT, 0, 0, comm, MPI_STATUS_IGNORE);
    //     D.set_subblock(recv_block);
    // }

    MPI_Bcast(D.vec.data(), n*n, MPI_INT, 0, comm);



    // std::this_thread::sleep_for(std::chrono::milliseconds(10*myrank));
    // // std::cout << "rank " << myrank << "init D: " << std::endl;
    // print_vec(D.vec, n, block_dim);
    // std::this_thread::sleep_for(std::chrono::seconds(1));



    MPI_Comm row_comm;
    MPI_Comm_split(comm, p_row, myrank, &row_comm);

    int row_npes;
    int row_myrank;

    MPI_Comm_size(row_comm, &row_npes);
    MPI_Comm_rank(row_comm, &row_myrank);


    MPI_Comm col_comm;
    MPI_Comm_split(comm, p_col, myrank, &col_comm);

    int col_npes;
    int col_myrank;

    MPI_Comm_size(col_comm, &col_npes);
    MPI_Comm_rank(col_comm, &col_myrank);



    for (int k = 0; k < n; k++) {

        int k_idx = k / block_dim;


        PBlock k_row_seg = D.get_subblock(1, block_dim, k, p_col * block_dim);
        MPI_Bcast(k_row_seg.vec.data(), block_dim, MPI_INT, k_idx, col_comm);
        D.set_subblock(k_row_seg);


        PBlock k_col_seg = D.get_subblock(block_dim, 1, p_row*block_dim, k);
        MPI_Bcast(k_col_seg.vec.data(), block_dim, MPI_INT, k_idx, row_comm);
        D.set_subblock(k_col_seg);
        // if (p_row == k_row_idx) {
        //     int bcast_from = k_row_idx;
        //     PBlock k_col_seg = D.get_subblock(block_dim, 1, p_row * block_dim, k);
        //     MPI_Bcast(k_col_seg.vec.data(), block_dim, MPI_INT, bcast_from, row_comm);
        //     D.set_subblock(k_col_seg);
        // }

        MPI_Barrier(comm);

        for (int i = 0; i < block_dim; i++) {
            for (int j = 0; j < block_dim; j++) {

                int idx = p_row * block_dim + i;
                int jdx = p_col * block_dim + j;



                int new_val = std::min(D.get(idx,jdx), D.get(idx, k) + D.get(k, jdx) );

                if (new_val != D.get(idx,jdx)) {
                    // std::cout << "updating at [" << idx << ", " << jdx << "]: " << D.get(idx,jdx) << "-->" << new_val << std::endl;
                }
                D.set(idx, jdx, new_val);
            }
        }


    }

    MPI_Barrier(comm);


    // std::cout << std::endl;
    //
    // std::this_thread::sleep_for(std::chrono::milliseconds(10*myrank));
    // std::cout << "rank " << myrank << " final D: " << std::endl;
    // print_vec(D.vec, n, block_dim);
    // std::this_thread::sleep_for(std::chrono::seconds(1));


    if (myrank == 0) {
        for (int i = 1; i < npes; i++) {
            int recv_row = i / npes_dim;
            int recv_col = i % npes_dim;

            PBlock recv_block = PBlock(block_dim, block_dim, recv_row * block_dim, recv_col * block_dim);
            MPI_Recv(recv_block.vec.data(), block_dim*block_dim, MPI_INT, i, 0, comm, MPI_STATUS_IGNORE);

            D.set_subblock(recv_block);
        }
    }
    else {
        PBlock myblock = D.get_subblock(block_dim, block_dim, p_row * block_dim, p_col * block_dim);
        MPI_Send(myblock.vec.data(), block_dim*block_dim, MPI_INT, 0, 0, comm);
    }


    // if (myrank == 0) {
    //     d = out.vec;
    // }

    // print_vec(D.vec);

    if (myrank == 0) {
        print_vec(D.vec, n, block_dim);

        // std::vector<int> test_input = d;
        // std::cout << "reference solution: " << std::endl;
        // sequential_floyd(test_input, n);
        // print_vec(test_input, n, block_dim);


        if (!pad_even) {
            d = D.vec;
        }
        else {
            PBlock DUnpadded = D.get_subblock(n-1, n-1, 0, 0);
            d = DUnpadded.vec;
        }
        // std::this_thread::sleep_for(std::chrono::seconds(1));
        //
    }


}

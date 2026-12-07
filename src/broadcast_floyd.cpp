#include "floyd.hpp"
#include <cmath>
#include <valarray>
#include <chrono>
#include "common.hpp"
#include <thread>
#include <array>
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


int digits(int n) {
    if (n == 0) return 1;
    // Cast to long long before abs() to avoid INT_MIN overflow
    return static_cast<int>(std::log10(std::abs(static_cast<long long>(n)))) + 1;
}

void printMatrix(const std::vector<int>& flat, int rows, int cols, int p_rows, int p_cols) {
    return;
    std::string str = "";
    for (int r = 0; r < rows; ++r) {
        if (r != 0 && r%p_rows == 0) str.append("\n");
        for (int c = 0; c < cols; ++c) {
            if (c != 0 && c%p_cols == 0) str.append("  ");

            int n = flat[r * cols + c];
            std::string val = std::to_string(n);
            if (n == INF) {
                val = "II  ";
                str.append(val);
            }
            else {
                str.append(val);
                for (int i = digits(n); i < 4; i++) {
                    str.append(" ");
                }
            }



        }
        str.append("\n");

    }
    // std::cout << str << std::endl;
}



struct PBlock {

    PBlock(const std::vector<int> flat_vec, int number_rows, int number_cols, int offset_rows, int offset_cols) {
        vec = flat_vec;
        n_rows = number_rows;
        n_cols = number_cols;

        k_off_row = offset_rows;
        k_off_col = offset_cols;
    }

    PBlock(int number_rows, int number_cols, int offset_rows, int offset_cols) {
        vec.resize(number_rows * number_cols, INF);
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

    void print(int p_rows, int p_cols) {
        return;
        // printMatrix(vec, n_rows, n_cols, p_rows, p_cols);
    }
};





void broadcast_floyd(std::vector<int>& d, int n, MPI_Comm comm) {


    int npes;
    int myrank;


    MPI_Comm_size(comm, &npes);
    MPI_Comm_rank(comm, &myrank);

    int _dims[2] = {0, 0};
    MPI_Dims_create(npes, 2, _dims);

    int periods[2] = {0, 0}; // Set to 1 if periodic boundaries are needed
    MPI_Comm cart_comm;
    MPI_Cart_create(comm, 2, _dims, periods, 0, &cart_comm);


    int coords[2];
    MPI_Cart_coords(cart_comm, myrank, 2,  coords );

    std::vector<int> npes_dim = {_dims[0], _dims[1]};




    std::vector<int> block_dim = {
        int(ceil(float(n) / float(npes_dim[0]))),
        int(ceil(float(n) / float(npes_dim[1])))
    };

    int pad_r = n - block_dim[0] * npes_dim[0];
    int pad_c = n - block_dim[1] * npes_dim[1];


    int p_row = coords[0];
    int p_col = coords[1];

    // if (myrank == 0) {
    //     // std::cout << "n: " << n << std::endl;
    //     // std::cout << "npes_dim : " << npes_dim[0] << ", " << npes_dim[1] << std::endl;
    //     // std::cout << "block_dim: " << block_dim[0] << ", " << block_dim[1] << std::endl;
    //     // std::cout << "D dim: " << block_dim[0]*npes_dim[0] << ", " << block_dim[1] * npes_dim[1] << std::endl;
    // }

    PBlock D = PBlock( block_dim[0]*npes_dim[0], block_dim[1] * npes_dim[1], 0, 0);

    if (myrank == 0) {
        PBlock unpadded_D = PBlock(d, n, n, 0, 0);
        D.set_subblock(unpadded_D);
    }
    else {
        for (int i = 0; i < n; i++) {
            D.set(i,i,0);
        }
    }




    if (myrank == 0)    D.print(block_dim[0], block_dim[1]);



    if (myrank == 0) {
        for (int i = 0; i < npes_dim[0]; i++) {
            for (int j = 0; j < npes_dim[1]; j++) {

                PBlock send_block = D.get_subblock(block_dim[0], block_dim[1], block_dim[0]*i, block_dim[1]*j);
                int target_coords[2] = {i,j};
                int target_rank;
                if (target_coords[0] == coords[0] && target_coords[1] == coords[1]) continue;

                MPI_Cart_rank(cart_comm, target_coords, &target_rank);

                MPI_Send(send_block.vec.data(), send_block.vec.size(), MPI_INT, target_rank, 0, cart_comm);
            }
        }


        PBlock my_subblock = D.get_subblock(block_dim[0], block_dim[1], 0, 0);
        D.vec = std::vector<int>(D.vec.size(), INF);
        D.set_subblock(my_subblock);
    }
    else {

        PBlock recv_block = D.get_subblock(block_dim[0], block_dim[1], block_dim[0]*p_row, block_dim[1]*p_col);
        MPI_Recv(recv_block.vec.data(), recv_block.vec.size(), MPI_INT, 0, 0, cart_comm, MPI_STATUS_IGNORE);
        D.set_subblock(recv_block);
    }

    std::this_thread::sleep_for(std::chrono::milliseconds(10*myrank));
    // std::cout << "rank " << myrank << " init D: " << std::endl;
    D.print(block_dim[0], block_dim[1]);
    std::this_thread::sleep_for(std::chrono::seconds(1));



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

    // std::cout << "rank " << myrank << " row_npes: " << row_npes << std::endl;

    // std::cout << "rank " << myrank << " col_npes: " << col_npes << std::endl;




    for (int k = 0; k < n; k++) {


        int k_idx_c = k / block_dim[0];
        int k_idx_r = k / block_dim[1];

        if (myrank == 0) {
            // std::cout << "Broadcasting row from " << k_idx_c << std::endl;
        }


        PBlock k_row_seg = D.get_subblock(1, block_dim[1], k, p_col * block_dim[1]);
        MPI_Bcast(k_row_seg.vec.data(), block_dim[1], MPI_INT, k_idx_c, col_comm);
        D.set_subblock(k_row_seg);

        if (myrank == 0) {
            // std::cout << "Broadcasting col from " << k_idx_r << std::endl;
        }


        PBlock k_col_seg = D.get_subblock(block_dim[0], 1, p_row*block_dim[0], k);
        MPI_Bcast(k_col_seg.vec.data(), block_dim[0], MPI_INT, k_idx_r, row_comm);
        D.set_subblock(k_col_seg);




        for (int i = 0; i < block_dim[0]; i++) {
            for (int j = 0; j < block_dim[1]; j++) {

                int idx = p_row * block_dim[0] + i;
                int jdx = p_col * block_dim[1] + j;

                int new_val = std::min(D.get(idx,jdx), D.get(idx, k) + D.get(k, jdx) );

                if (new_val != D.get(idx,jdx)) {
                    // // std::cout << "updating at [" << idx << ", " << jdx << "]: " << D.get(idx,jdx) << "-->" << new_val << std::endl;
                }
                D.set(idx, jdx, new_val);
            }
        }

    }



    // // std::cout << std::endl;
    //
    // std::this_thread::sleep_for(std::chrono::milliseconds(10*myrank));
    // // std::cout << "rank " << myrank << " final D: " << std::endl;
    // print_vec(D.vec, n, block_dim);
    // std::this_thread::sleep_for(std::chrono::seconds(1));


    if (myrank == 0) {
        for (int i = 1; i < npes; i++) {

            int recv_row = i / npes_dim[1];
            int recv_col = i % npes_dim[1];

            PBlock recv_block = PBlock(block_dim[0], block_dim[1], recv_row * block_dim[0], recv_col * block_dim[1]);
            MPI_Recv(recv_block.vec.data(), block_dim[0]*block_dim[1], MPI_INT, i, 0, cart_comm, MPI_STATUS_IGNORE);

            D.set_subblock(recv_block);
        }
    }
    else {
        PBlock myblock = D.get_subblock(block_dim[0], block_dim[1], p_row * block_dim[0], p_col * block_dim[1]);
        MPI_Send(myblock.vec.data(), block_dim[0]*block_dim[1], MPI_INT, 0, 0, cart_comm);
    }

    if (myrank == 0) {

        d = D.get_subblock(n,n,0,0).vec;
    }


}

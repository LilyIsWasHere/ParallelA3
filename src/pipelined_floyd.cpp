#include <chrono>

#include "floyd.hpp"
#include <cmath>
#include <valarray>
#include <chrono>
#include "common.hpp"
#include <thread>
#include <array>
#include <sys/socket.h>

// Requirement 2: parallel Floyd with the updated costs pipelined through
// one-to-one messages (Section 10.4.2, "Speeding Things Up", Figure 10.9).
// See include/floyd.hpp for the exact contract.
//
// TODO(student): the same partition, distribution and collection as
// broadcast_floyd (share the code if you like), but iteration k must not use
// a broadcast or a barrier. Questions to settle:
//   * Who sends row k / column k first, and to which neighbours?
//   * A process that receives a piece forwards it to the neighbour on the
//     other side. Who does not forward (Figure 10.9)?
//   * A process starts iteration k as soon as its own pieces have arrived, so
//     neighbours may be in different iterations. How do you avoid a deadlock
//     (blocking sends to a neighbour that is waiting for someone else)?
//   * If you use MPI_Isend, the buffer must not change until the send is
//     complete. When is it safe to reuse it?
//   * How does a receiver know that a message belongs to iteration k and not
//     k + 1? (Tags, or MPI's non-overtaking rule.)
// The stub leaves d unchanged, so bin/pipelined reports ok=0.

int digits(int n) {
    if (n == 0) return 1;
    // Cast to long long before abs() to avoid INT_MIN overflow
    return static_cast<int>(std::log10(std::abs(static_cast<long long>(n)))) + 1;
}

void printMatrix(const std::vector<int>& flat, int rows, int cols, int p_rows, int p_cols) {
    return;
    std::string str = "";
    for (int i = 0; i < cols*4;i++) str.append("-");
    str.append("\n");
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
    str.append("\n");
    for (int i = 0; i < cols*4;i++) str.append("-");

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
        // printMatrix(vec, n_rows, n_cols, p_rows, p_cols);
    }
};


void pipelined_floyd(std::vector<int>& d, int n, MPI_Comm comm) {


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
    //     // // std::cout << "n: " << n << std::endl;
    //     // // std::cout << "npes_dim : " << npes_dim[0] << ", " << npes_dim[1] << std::endl;
    //     // // std::cout << "block_dim: " << block_dim[0] << ", " << block_dim[1] << std::endl;
    //     // // std::cout << "D dim: " << block_dim[0]*npes_dim[0] << ", " << block_dim[1] * npes_dim[1] << std::endl;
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


    // MPI_Bcast(D.vec.data(), D.vec.size(), MPI_INT, 0, cart_comm);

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



    // // std::this_thread::sleep_for(std::chrono::milliseconds(10*myrank));
    // // std::cout << "rank " << myrank << " init D: " << std::endl;
    // D.print(block_dim[0], block_dim[1]);
    // // std::this_thread::sleep_for(std::chrono::seconds(1));



    int up, down, left, right;
    MPI_Cart_shift(cart_comm, 0, 1, &up, &down);
    MPI_Cart_shift(cart_comm, 1, 1, &left, &right);

    PBlock R = PBlock(n, n, 0, 0);
    R.vec = std::vector<int>(n*n, -1);

    for (int k = 0; k < n; k++) {
        // std::this_thread::sleep_for(std::chrono::milliseconds(10));

        // When I get the relevant segments of the matrix for k, I compute Dk

        int k_idx_c = k / block_dim[0];
        int k_idx_r = k / block_dim[1];

        int row_recv_coords[2] = {coords[0]+1, coords[1]};
        int col_recv_coords[2] = {coords[0], coords[1]+1};

        MPI_Request reqs[4];
        int req_count = 0;

        // 1. Propagate Row k vertically
        PBlock k_row_seg = D.get_subblock(1, block_dim[1], k, p_col * block_dim[1]);

        if (p_row == k_idx_r) {
            if (up != MPI_PROC_NULL)
                MPI_Isend(k_row_seg.vec.data(), k_row_seg.vec.size(), MPI_INT, up, k, cart_comm, &reqs[req_count++]);
            if (down != MPI_PROC_NULL)
                MPI_Isend(k_row_seg.vec.data(), k_row_seg.vec.size(), MPI_INT, down, k, cart_comm, &reqs[req_count++]);
        } else if (p_row < k_idx_r) {
            MPI_Recv(k_row_seg.vec.data(), k_row_seg.vec.size(), MPI_INT, down, k, cart_comm, MPI_STATUS_IGNORE);
            // std::cout << "node [" << coords[0] << ", " <<coords[1] << "]" << "received row at k = " << k << std::endl;
            if (up != MPI_PROC_NULL)
                MPI_Isend(k_row_seg.vec.data(), k_row_seg.vec.size(), MPI_INT, up, k, cart_comm, &reqs[req_count++]);
            D.set_subblock(k_row_seg);
            R.set_subblock(k_row_seg);
        } else { // p_row > k_idx_row
            MPI_Recv(k_row_seg.vec.data(), k_row_seg.vec.size(), MPI_INT, up, k, cart_comm, MPI_STATUS_IGNORE);
            // std::cout << "node [" << coords[0] << ", " <<coords[1] << "]" << "received row at k = " << k << std::endl;

            if (down != MPI_PROC_NULL)
                MPI_Isend(k_row_seg.vec.data(), k_row_seg.vec.size(), MPI_INT, down, k, cart_comm, &reqs[req_count++]);
            D.set_subblock(k_row_seg);
            R.set_subblock(k_row_seg);
        }

        // 2. Propagate Column k horizontally
        PBlock k_col_seg = D.get_subblock(block_dim[0], 1, p_row*block_dim[0], k);

        if (p_col == k_idx_c) {
            if (left != MPI_PROC_NULL)
                MPI_Isend(k_col_seg.vec.data(), k_col_seg.vec.size(), MPI_INT, left, k + n, cart_comm, &reqs[req_count++]);
            if (right != MPI_PROC_NULL)
                MPI_Isend(k_col_seg.vec.data(), k_col_seg.vec.size(), MPI_INT, right, k + n, cart_comm, &reqs[req_count++]);
        } else if (p_col < k_idx_c) {
            MPI_Recv(k_col_seg.vec.data(), k_col_seg.vec.size(), MPI_INT, right, k + n, cart_comm, MPI_STATUS_IGNORE);
            // std::cout << "node [" << coords[0] << ", " <<coords[1] << "]" << "received col at k = " << k << std::endl;

            if (left != MPI_PROC_NULL)
                MPI_Isend(k_col_seg.vec.data(), k_col_seg.vec.size(), MPI_INT, left, k + n, cart_comm, &reqs[req_count++]);
            D.set_subblock(k_col_seg);
            R.set_subblock(k_col_seg);
        } else { // my_col > owner_col
            MPI_Recv(k_col_seg.vec.data(), k_col_seg.vec.size(), MPI_INT, left, k + n, cart_comm, MPI_STATUS_IGNORE);
            // std::cout << "node [" << coords[0] << ", " <<coords[1] << "]" << "received col at k = " << k << std::endl;

            if (right != MPI_PROC_NULL)
                MPI_Isend(k_col_seg.vec.data(), k_col_seg.vec.size(), MPI_INT, right, k + n, cart_comm, &reqs[req_count++]);
            D.set_subblock(k_col_seg);
            R.set_subblock(k_col_seg);
        }




        int i_offset = block_dim[0]*p_row;
        int j_offset = block_dim[1]*p_col;
        for (int i = i_offset; i < i_offset + block_dim[0]; i++) {
            int dik = D.get_k(i, k);
            for (int j = j_offset; j < j_offset + block_dim[1]; j++) {

                int new_dist = dik + D.get_k(k,j);
                if (new_dist < D.get_k(i,j)) {
                    // std::cout << "node [" << coords[0] << ", " <<coords[1] << "] updating D[" << i << ", " << j << "]" << " = " << new_dist << std::endl;
                    D.set_k(i,j, new_dist);
                }
            }
        }

        MPI_Waitall(req_count, reqs, MPI_STATUSES_IGNORE);


    }



    // // // std::cout << std::endl;
    //
    // // std::this_thread::sleep_for(std::chrono::milliseconds(10*myrank));
    // // // std::cout << "rank " << myrank << " final D: " << std::endl;
    // print_vec(D.vec, n, block_dim);
    // // std::this_thread::sleep_for(std::chrono::seconds(1));
    // std::cout << std::endl;
    // std::this_thread::sleep_for(std::chrono::milliseconds(10*myrank));
    // std::cout << "rank " << myrank << " final D: " << std::endl;
    D.print(block_dim[0], block_dim[1]);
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



        D.print(block_dim[0], block_dim[1]);

        // std::cout << "seq ref: " << std::endl;
        std::vector<int> d_clone =d;
        sequential_floyd(d_clone, n);
        PBlock Ref = PBlock(d_clone, n, n, 0, 0);
        Ref.print(block_dim[0], block_dim[1]);

        d = D.get_subblock(n,n,0,0).vec;
    }


}

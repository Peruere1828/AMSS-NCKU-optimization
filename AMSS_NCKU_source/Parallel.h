
#ifndef PARALLEL_H
#define PARALLEL_H

#include <iostream>
#include <iomanip>
#include <fstream>
#include <cstdlib>
#include <cstdio>
#include <string>
#include <cmath>
#include <new>
using namespace std;

#include "Parallel_bam.h"
#include "var.h"
#include "MPatch.h"
#include "Block.h"
#include "MyList.h"
#include "macrodef.h" //need dim; ghost_width; CONTRACT
namespace Parallel
{
  struct gridseg
  {
    double llb[dim];
    double uub[dim];
    int shape[dim];
    double illb[dim], iuub[dim]; // only use for OutBdLow2Hi
    Block *Bg;
  };
  int partition1(int &nx, int split_size, int min_width, int cpusize, int shape);    // special for 1 diemnsion
  int partition2(int *nxy, int split_size, int *min_width, int cpusize, int *shape); // special for 2 diemnsions
  int partition3(int *nxyz, int split_size, int *min_width, int cpusize, int *shape);
  MyList<Block> *distribute(MyList<Patch> *PatchLIST, int cpusize, int ingfsi, int fngfs, bool periodic, int nodes = 0); // produce corresponding Blocks
  void KillBlocks(MyList<Patch> *PatchLIST);

  void setfunction(MyList<Block> *BlL, var *vn, double func(double x, double y, double z));
  void setfunction(int rank, MyList<Block> *BlL, var *vn, double func(double x, double y, double z));
  void writefile(double time, int nx, int ny, int nz, double xmin, double xmax, double ymin, double ymax,
                 double zmin, double zmax, char *filename, double *data_out);
  void writefile(double time, int nx, int ny, double xmin, double xmax, double ymin, double ymax,
                 char *filename, double *datain);
  void getarrayindex(int DIM, int *shape, int *index, int n);
  int getarraylocation(int DIM, int *shape, int *index);
  void copy(int DIM, double *llbout, double *uubout, int *Dshape, double *DD, double *llbin, double *uubin,
            int *shape, double *datain, double *llb, double *uub);
  void Dump_CPU_Data(MyList<Block> *BlL, MyList<var> *DumpList, char *tag, double time, double dT);
  void Dump_Data(MyList<Patch> *PL, MyList<var> *DumpList, char *tag, double time, double dT);
  void Dump_Data(Patch *PP, MyList<var> *DumpList, char *tag, double time, double dT, int grd);
  double *Collect_Data(Patch *PP, var *VP);
  void d2Dump_Data(MyList<Patch> *PL, MyList<var> *DumpList, char *tag, double time, double dT);
  void d2Dump_Data(Patch *PP, MyList<var> *DumpList, char *tag, double time, double dT, int grd);
  void Dump_Data0(Patch *PP, MyList<var> *DumpList, char *tag, double time, double dT);
  double global_interp(int DIM, int *ext, double **CoX, double *datain,
                       double *poX, int ordn, double *SoA, int Symmetry);
  double global_interp(int DIM, int *ext, double **CoX, double *datain,
                       double *poX, int ordn);
  double Lagrangian_Int(double x, int npts, double *xpts, double *funcvals);
  double LagrangePoly(double x, int pt, int npts, double *xpts);
  MyList<gridseg> *build_complete_gsl(Patch *Pat);
  MyList<gridseg> *build_complete_gsl(MyList<Patch> *PatL);
  MyList<gridseg> *build_complete_gsl_virtual(MyList<Patch> *PatL);
  MyList<gridseg> *build_complete_gsl_virtual2(MyList<Patch> *PatL);        // - buffer
  MyList<gridseg> *build_owned_gsl0(Patch *Pat, int rank_in);               // - ghost without extension, special for Sync usage
  MyList<gridseg> *build_owned_gsl1(Patch *Pat, int rank_in);               // - ghost, similar to build_owned_gsl0 but extend one point on left side for vertex grid
  MyList<gridseg> *build_owned_gsl2(Patch *Pat, int rank_in);               // - buffer - ghost
  MyList<gridseg> *build_owned_gsl3(Patch *Pat, int rank_in, int Symmetry); // - ghost - BD ghost
  MyList<gridseg> *build_owned_gsl4(Patch *Pat, int rank_in, int Symmetry); // - buffer - ghost - BD ghost
  MyList<gridseg> *build_owned_gsl5(Patch *Pat, int rank_in);               // similar to build_owned_gsl2 but no extension
  MyList<gridseg> *build_owned_gsl(MyList<Patch> *PatL, int rank_in, int type, int Symmetry);
  void build_gstl(MyList<gridseg> *srci, MyList<gridseg> *dsti, MyList<gridseg> **out_src, MyList<gridseg> **out_dst);
  int data_packer(double *data, MyList<gridseg> *src, MyList<gridseg> *dst, int rank_in, int dir,
                  MyList<var> *VarLists, MyList<var> *VarListd, int Symmetry);
  void transfer(MyList<gridseg> **src, MyList<gridseg> **dst,
                MyList<var> *VarList1 /* source */, MyList<var> *VarList2 /*target */,
                int Symmetry);
  int data_packermix(double *data, MyList<gridseg> *src, MyList<gridseg> *dst, int rank_in, int dir,
                     MyList<var> *VarLists, MyList<var> *VarListd, int Symmetry);
  void transfermix(MyList<gridseg> **src, MyList<gridseg> **dst,
                   MyList<var> *VarList1 /* source */, MyList<var> *VarList2 /*target */,
                   int Symmetry);
  void Sync(Patch *Pat, MyList<var> *VarList, int Symmetry);
  void Sync(MyList<Patch> *PatL, MyList<var> *VarList, int Symmetry);
  void OutBdLow2Hi(Patch *Patc, Patch *Patf,
                   MyList<var> *VarList1 /* source */, MyList<var> *VarList2 /* target */,
                   int Symmetry);
  void OutBdLow2Hi(MyList<Patch> *PatcL, MyList<Patch> *PatfL,
                   MyList<var> *VarList1 /* source */, MyList<var> *VarList2 /* target */,
                   int Symmetry);
  void OutBdLow2Himix(Patch *Patc, Patch *Patf,
                      MyList<var> *VarList1 /* source */, MyList<var> *VarList2 /* target */,
                      int Symmetry);
  void OutBdLow2Himix(MyList<Patch> *PatcL, MyList<Patch> *PatfL,
                      MyList<var> *VarList1 /* source */, MyList<var> *VarList2 /* target */,
                      int Symmetry);
  void Prolong(Patch *Patc, Patch *Patf,
               MyList<var> *VarList1 /* source */, MyList<var> *VarList2 /* target */,
               int Symmetry);
  void Prolongint(Patch *Patc, Patch *Patf,
                  MyList<var> *VarList1 /* source */, MyList<var> *VarList2 /* target */,
                  int Symmetry);
  void Restrict(MyList<Patch> *PatcL, MyList<Patch> *PatfL,
                MyList<var> *VarList1 /* source */, MyList<var> *VarList2 /* target */,
                int Symmetry);
  void Restrict_after(MyList<Patch> *PatcL, MyList<Patch> *PatfL,
                      MyList<var> *VarList1 /* source */, MyList<var> *VarList2 /* target */,
                      int Symmetry); // for -ghost - BDghost
  MyList<Parallel::gridseg> *build_PhysBD_gsl(Patch *Pat);
  MyList<Parallel::gridseg> *build_ghost_gsl(MyList<Patch> *PatL);
  MyList<Parallel::gridseg> *build_ghost_gsl(Patch *Pat);
  MyList<Parallel::gridseg> *build_buffer_gsl(Patch *Pat);
  MyList<Parallel::gridseg> *build_buffer_gsl(MyList<Patch> *PatL);
  MyList<Parallel::gridseg> *gsl_subtract(MyList<Parallel::gridseg> *A, MyList<Parallel::gridseg> *B);
  MyList<Parallel::gridseg> *gs_subtract(MyList<Parallel::gridseg> *A, MyList<Parallel::gridseg> *B);
  MyList<Parallel::gridseg> *gsl_and(MyList<Parallel::gridseg> *A, MyList<Parallel::gridseg> *B);
  MyList<Parallel::gridseg> *gs_and(MyList<Parallel::gridseg> *A, MyList<Parallel::gridseg> *B);
  MyList<Parallel::gridseg> *clone_gsl(MyList<Parallel::gridseg> *p, bool first_only);
  MyList<Parallel::gridseg> *build_bulk_gsl(Patch *Pat); // similar to build_owned_gsl0 but does not care rank issue
  MyList<Parallel::gridseg> *build_bulk_gsl(Block *bp, Patch *Pat);
  void build_PhysBD_gstl(Patch *Pat, MyList<Parallel::gridseg> *srci, MyList<Parallel::gridseg> *dsti,
                         MyList<Parallel::gridseg> **out_src, MyList<Parallel::gridseg> **out_dst);
  void PeriodicBD(Patch *Pat, MyList<var> *VarList, int Symmetry);
  double L2Norm(Patch *Pat, var *vf);
  void checkgsl(MyList<Parallel::gridseg> *pp, bool first_only);
  void checkvarl(MyList<var> *pp, bool first_only);
  MyList<Parallel::gridseg> *divide_gsl(MyList<Parallel::gridseg> *p, Patch *Pat);
  MyList<Parallel::gridseg> *divide_gs(MyList<Parallel::gridseg> *p, Patch *Pat);
  void prepare_inter_time_level(Patch *Pat,
                                MyList<var> *VarList1 /* source (t+dt) */, MyList<var> *VarList2 /* source (t) */,
                                MyList<var> *VarList3 /* target (t+a*dt) */, int tindex);
  void prepare_inter_time_level(Patch *Pat,
                                MyList<var> *VarList1 /* source (t+dt) */, MyList<var> *VarList2 /* source (t) */,
                                MyList<var> *VarList3 /* source (t-dt) */, MyList<var> *VarList4 /* target (t+a*dt) */, int tindex);
  void prepare_inter_time_level(MyList<Patch> *PatL,
                                MyList<var> *VarList1 /* source (t+dt) */, MyList<var> *VarList2 /* source (t) */,
                                MyList<var> *VarList3 /* target (t+a*dt) */, int tindex);
  void prepare_inter_time_level(MyList<Patch> *Pat,
                                MyList<var> *VarList1 /* source (t+dt) */, MyList<var> *VarList2 /* source (t) */,
                                MyList<var> *VarList3 /* source (t-dt) */, MyList<var> *VarList4 /* target (t+a*dt) */, int tindex);
  void merge_gsl(MyList<gridseg> *&A, const double ratio);
  bool merge_gs(MyList<gridseg> *D, MyList<gridseg> *B, MyList<gridseg> *&C, const double ratio);
  // Add ghost region to tangent plane
  // we assume the grids have the same resolution
  void add_ghost_touch(MyList<gridseg> *&A);
  void cut_gsl(MyList<gridseg> *&A);
  bool cut_gs(MyList<gridseg> *D, MyList<gridseg> *B, MyList<gridseg> *&C);
  MyList<Parallel::gridseg> *gs_subtract_virtual(MyList<Parallel::gridseg> *A, MyList<Parallel::gridseg> *B);
  void fill_level_data(MyList<Patch> *PatLd, MyList<Patch> *PatLs, MyList<Patch> *PatcL,
                       MyList<var> *OldList, MyList<var> *StateList, MyList<var> *FutureList,
                       MyList<var> *tmList, int Symmetry, bool BB, bool CC);
  bool PatList_Interp_Points(MyList<Patch> *PatL, MyList<var> *VarList,
                             int NN, double **XX,
                             double *Shellf, int Symmetry);
  void aligncheck(double *bbox0, double *bboxl, int lev, double *DH0, int *shape);
  bool point_locat_gsl(double *pox, MyList<Parallel::gridseg> *gsl);
  void checkpatchlist(MyList<Patch> *PatL, bool buflog);

  double L2Norm(Patch *Pat, var *vf, MPI_Comm Comm_here);
  bool PatList_Interp_Points(MyList<Patch> *PatL, MyList<var> *VarList,
                             int NN, double **XX,
                             double *Shellf, int Symmetry, MPI_Comm Comm_here);
#if (PSTR == 1 || PSTR == 2 || PSTR == 3)
  MyList<Block> *distribute(MyList<Patch> *PatchLIST, int cpusize, int ingfsi, int fngfsi,
                            bool periodic, int start_rank, int end_rank, int nodes = 0);
#endif
}


#include <utility>
#include <vector>
#include <new>
#include <cstring>
#include <memory>
namespace Rewrite_DataStructure {
class ArenaAllocator {
public:
    explicit ArenaAllocator(size_t initial_size = 100 * 1024 * 1024)
        : next_block_size_(initial_size) {
        allocate_new_block(initial_size);
    }

    ~ArenaAllocator() {
        for (char* block : blocks_) {
            delete[] block;
        }
    }

    ArenaAllocator(const ArenaAllocator&) = delete;
    ArenaAllocator& operator=(const ArenaAllocator&) = delete;

    // 分配单个对象
    template<typename T, typename... Args>
    T* alloc(Args&&... args) {
        // 1. 分配原始内存
        void* ptr = allocate_aligned(sizeof(T), alignof(T));
        
        // 2. 使用 placement new 在内存上构造对象
        return new (ptr) T(std::forward<Args>(args)...);
    }

    // ====================================================================
    // 新增方法：分配数组
    // ====================================================================
    template<typename T>
    T* alloc_array(size_t count) {
        // 对于零长度数组，返回 nullptr，行为与 `new T[0]` 类似
        if (count == 0) {
            return nullptr;
        }
        
        // 1. 分配原始、对齐的内存块
        void* ptr = allocate_aligned(sizeof(T) * count, alignof(T));

        // 2. 将内存清零。这对于指针数组尤其重要，
        //    可以确保所有指针初始为 nullptr，等同于 `new T*[count]()` 的行为。
        std::memset(ptr, 0, sizeof(T) * count);

        // 3. 返回指向数组起始位置的指针
        return static_cast<T*>(ptr);
    }

    void reset() {
        offset_ = 0;
        current_block_index_ = 0;
        current_block_data_ = blocks_.empty() ? nullptr : blocks_[0];
        current_block_size_ = block_sizes_.empty() ? 0 : block_sizes_[0];
    }

private:
    // 分配新内存块
    void allocate_new_block(size_t min_size) {
        size_t new_size = (min_size > next_block_size_) ? min_size : next_block_size_;
        
        char* new_block = new char[new_size];
        
        blocks_.push_back(new_block);
        block_sizes_.push_back(new_size);
        
        current_block_index_ = blocks_.size() - 1;
        current_block_data_ = new_block;
        current_block_size_ = new_size;
        offset_ = 0;

        next_block_size_ = new_size * 2;
    }

    // 内部核心函数：分配一块对齐的原始内存
    void* allocate_aligned(size_t size, size_t alignment) {
        void* current_ptr = current_block_data_ + offset_;
        size_t space = current_block_size_ - offset_;

        void* aligned_ptr = std::align(alignment, size, current_ptr, space);
        
        if (aligned_ptr == nullptr) {
            size_t required_size = size + alignment - 1;
            allocate_new_block(required_size);
            
            current_ptr = current_block_data_ + offset_;
            space = current_block_size_ - offset_;
            aligned_ptr = std::align(alignment, size, current_ptr, space);

            if (aligned_ptr == nullptr) {
                 throw std::bad_alloc();
            }
        }
        
        offset_ = (reinterpret_cast<char*>(aligned_ptr) - current_block_data_) + size;
        return aligned_ptr;
    }

    std::vector<char*> blocks_;
    std::vector<size_t> block_sizes_;
    size_t next_block_size_;
    
    size_t current_block_index_ = 0;
    char*  current_block_data_ = nullptr;
    size_t current_block_size_ = 0;
    size_t offset_ = 0;
};
template <typename T>
class SinglyLinkedList;

struct Sync_Gridseg {
    double llb[dim];
    double uub[dim];
    int shape[dim];
    Block *Bg;
};

struct SyncPattern {
    // 数组大小为 cpusize，下标对应目标/源 rank
    SinglyLinkedList<Sync_Gridseg>* send_lists = nullptr; 
    SinglyLinkedList<Sync_Gridseg>* recv_lists = nullptr;
    SyncPattern *nxt; // Sync中第一个为send_lists，patchlist中的从nxt入口的链表进入
    // bool is_build = false;
};
extern ArenaAllocator Sync_allocator;
void build_SyncPattern(MyList<Patch> *PatL, SyncPattern &pattern);
void Sync(MyList<Patch> *PatL, MyList<var> *VarList, int Symmetry, SyncPattern &pattern);

namespace buffer4sync_PatchList {
    extern int cpusize_;
    extern MyList<Parallel::gridseg> **src;
    extern MyList<Parallel::gridseg> **transfer_src;
    extern MyList<Parallel::gridseg> **transfer_dst;
    void init();
    void finalize();
}
namespace buffer4sync_PatchPtr {
    extern int cpusize_;
    extern MyList<Parallel::gridseg> **src;
    extern MyList<Parallel::gridseg> **transfer_src;
    extern MyList<Parallel::gridseg> **transfer_dst;
    void init();
    void finalize();
}
}
#endif /*PARALLEL_H */

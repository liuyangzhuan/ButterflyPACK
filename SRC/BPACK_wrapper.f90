! “ButterflyPACK” Copyright (c) 2018, The Regents of the University of California, through
! Lawrence Berkeley National Laboratory (subject to receipt of any required approvals from the
! U.S. Dept. of Energy). All rights reserved.

! If you have questions about your rights to use or distribute this software, please contact
! Berkeley Lab's Intellectual Property Office at  IPO@lbl.gov.

! NOTICE.  This Software was developed under funding from the U.S. Department of Energy and the
! U.S. Government consequently retains certain rights. As such, the U.S. Government has been
! granted for itself and others acting on its behalf a paid-up, nonexclusive, irrevocable
! worldwide license in the Software to reproduce, distribute copies to the public, prepare
! derivative works, and perform publicly and display publicly, and to permit other to do so.

! Developers: Yang Liu
!             (Lawrence Berkeley National Lab, Computational Research Division).
!> @file BPACK_wrapper.f90
!> @brief C++ interfaces for the high-level Fortran subroutines using iso_c_binding

#include "ButterflyPACK_config.fi"
module BPACK_wrapper
   use BPACK_DEFS
   use BPACK_structure
   use BPACK_factor
   use BPACK_constr
   use BPACK_randomMVP
#ifdef HAVE_OPENMP
   use omp_lib
#endif
   use MISC_Utilities
   use BPACK_Solve_Mul
   use Bplus_Utilities, only: BF_Switchlevel, BP_Mult
   use iso_c_binding

!> Opaque C BP handle. Callback values must outlive the bind(c) entry points;
!> pointers to VALUE dummy arguments would dangle after those calls return.
   type C_BP_handle
      type(blockplus) :: BP
      integer :: format
      type(c_funptr) :: dist = c_null_funptr, nearfar = c_null_funptr
      type(c_funptr) :: entry = c_null_funptr, entries = c_null_funptr
   end type C_BP_handle
   private :: C_BP_handle

interface
   subroutine c_bpack_h2_delete(h2_ptr) bind(c, name="c_bpack_h2_delete")
      use iso_c_binding
      type(c_ptr), value :: h2_ptr
   end subroutine c_bpack_h2_delete

   !>**** Frees the distributed64 state of a format 1, 2, 3 or 5 matrix (Bmatrix%dist64)
   subroutine c_bpack_dist64_delete(dist64_ptr) bind(c, name="c_bpack_dist64_delete")
      use iso_c_binding
      type(c_ptr), value :: dist64_ptr
   end subroutine c_bpack_dist64_delete

   !>**** The C++ wrapper applies an H2 matrix (format 7), which BPACK_Inv_Mult
   !> and BPACK_Mult have no case for.  These two catch, so a failure does not
   !> unwind through the Fortran frame that called them.
   subroutine c_bpack_h2_inv_mult(trans, xin, xout, Ninloc, Noutloc, Ncol, bmat, option, stats, ptree) bind(c, name="c_bpack_h2_inv_mult")
      use iso_c_binding
      character(kind=c_char) :: trans(*)
      DT :: xin(*), xout(*)
      integer(c_int) :: Ninloc, Noutloc, Ncol
      type(c_ptr) :: bmat, option, stats, ptree
   end subroutine c_bpack_h2_inv_mult

   subroutine c_bpack_h2_mult(trans, xin, xout, Ninloc, Noutloc, Ncol, bmat, option, stats, ptree) bind(c, name="c_bpack_h2_mult")
      use iso_c_binding
      character(kind=c_char) :: trans(*)
      DT :: xin(*), xout(*)
      integer(c_int) :: Ninloc, Noutloc, Ncol
      type(c_ptr) :: bmat, option, stats, ptree
   end subroutine c_bpack_h2_mult
end interface

contains

!>****** Fortran interface for the matvec function required by BPACK_construction_Matvec, inside which a c++ function pointer ker%C_FuncHMatVec is called \n
   !>******! It is assumed the ker%C_FuncHMatVec interfaces with local input and output vectors, which assume an already ordered hierarchical matrix
   !> @param ker: the structure containing kernel quantities
   !> @param Vin: input vector
   !> @param Vout: output vector
   !> @param M: (local) row dimension of the matrix
   !> @param N: (local) column dimension of the matrix
   !> @param trans: 'N', 'C' or 'T'
   !> @param num_vect: number of vectors
   subroutine matvec_user_C(trans, M, N, num_vect, Vin, Vout, ker)

      integer, INTENT(IN):: M, N, num_vect
      DT::Vin(:, :), Vout(:, :)
      type(kernelquant)::ker
      character trans

      procedure(C_HMatVec), POINTER :: proc

      call c_f_procpointer(ker%C_FuncHMatVec, proc)
      if (trans == 'N') then  ! note that C_HMatVec takes Nin Nout, instead of takes M,N, so if statement is needed here
         call proc(trans//c_null_char, N, M, num_vect, Vin, Vout, ker%C_QuantApp)
      else
         call proc(trans//c_null_char, M, N, num_vect, Vin, Vout, ker%C_QuantApp)
      endif
      return

   end subroutine matvec_user_C


!>****** Fortran interface for a C/C++ preconditioner matvec used by blackbox iterative solvers
   subroutine matvec_precon_user_C(trans, M, N, num_vect, Vin, Vout, ker)

      integer, INTENT(IN):: M, N, num_vect
      DT::Vin(:, :), Vout(:, :)
      type(kernelquant)::ker
      character trans

      procedure(C_HMatVec), POINTER :: proc

      call c_f_procpointer(ker%C_FuncHPreconMatVec, proc)
      if (trans == 'N') then
         call proc(trans//c_null_char, N, M, num_vect, Vin, Vout, ker%C_QuantApp)
      else
         call proc(trans//c_null_char, M, N, num_vect, Vin, Vout, ker%C_QuantApp)
      endif
      return

   end subroutine matvec_precon_user_C


!>****** Fortran interface for the matvec function required by BPACK_construction_Matvec, inside which a c++ function pointer ker%C_FuncHMatVec is called \n
   !>******! It is assumed the ker%C_FuncHMatVec interfaces with local input and output vectors, which assume an already ordered hierarchical matrix
   !> @param ker: the structure containing kernel quantities
   !> @param Vin: input vector
   !> @param Vout: output vector
   !> @param M: (local) row dimension of the matrix
   !> @param N: (local) column dimension of the matrix
   !> @param trans: 'N', 'C' or 'T'
   !> @param num_vect: number of vectors
   subroutine matvec_user_C_MD(Ndim, trans, M, N, num_vect, Vin, Vout, ker)

      integer :: Ndim
      integer, INTENT(IN):: M(Ndim), N(Ndim), num_vect
      DT::Vin(:, :), Vout(:, :)
      type(kernelquant)::ker
      character trans

      procedure(C_HMatVec_MD), POINTER :: proc

      call c_f_procpointer(ker%C_FuncHMatVec_MD, proc)
      if (trans == 'N') then  ! note that C_HMatVec takes Nin Nout, instead of takes M,N, so if statement is needed here
         call proc(Ndim, trans//c_null_char, N, M, num_vect, Vin, Vout, ker%C_QuantApp)
      else
         call proc(Ndim, trans//c_null_char, M, N, num_vect, Vin, Vout, ker%C_QuantApp)
      endif
      return

   end subroutine matvec_user_C_MD


!>****** Fortran interface for a C/C++ tensor preconditioner matvec used by blackbox iterative solvers
   subroutine matvec_precon_user_C_MD(Ndim, trans, M, N, num_vect, Vin, Vout, ker)

      integer :: Ndim
      integer, INTENT(IN):: M(Ndim), N(Ndim), num_vect
      DT::Vin(:, :), Vout(:, :)
      type(kernelquant)::ker
      character trans

      procedure(C_HMatVec_MD), POINTER :: proc

      call c_f_procpointer(ker%C_FuncHPreconMatVec_MD, proc)
      if (trans == 'N') then
         call proc(Ndim, trans//c_null_char, N, M, num_vect, Vin, Vout, ker%C_QuantApp)
      else
         call proc(Ndim, trans//c_null_char, M, N, num_vect, Vin, Vout, ker%C_QuantApp)
      endif
      return

   end subroutine matvec_precon_user_C_MD


!>****** Fortran interface for the matvec function required by BF_randomized, inside which a c++ function pointer ker%C_FuncBMatVec is called \n
   !>******! It is assumed the ker%C_FuncBMatVec does not need ldi and ldo! \n
   !>******! It is assumed the ker%C_FuncBMatVec interfaces with local input and output vectors, which assume already ordered rows/columns
   !> @param ker: the structure containing kernel quantities
   !> @param block_o: not referenced
   !> @param trans: 'N', 'C' or 'T'
   !> @param M: (local) row dimension of the block
   !> @param N: (local) column dimension of the block
   !> @param num_vect: number of vectors
   !> @param Vin: input vector
   !> @param ldi: leading dimension of Vin, needs to be M or N depending on trans
   !> @param Vout: output vector
   !> @param ldo: leading dimension of Vout, needs to be M or N depending on trans
   !> @param a: Vout = a*A*Vin + b*Vout
   !> @param b: Vout = a*A*Vin + b*Vout
   !> @param ptree: the structure containing process tree
   !> @param stats: the structure containing statistics
   !> @param operand1: not referenced
   subroutine Bmatvec_user_C(ker, block_o, trans, M, N, num_vect, Vin, ldi, Vout, ldo, a, b, ptree, stats, operand1)
      implicit none
      class(*)::ker
      class(*), optional::operand1
      type(matrixblock)::block_o
      character trans
      integer M, N, num_vect
      type(proctree)::ptree
      type(Hstat)::stats
      integer ldi, ldo
      DT :: Vin(ldi, *), Vout(ldo, *), a, b
      procedure(C_BMatVec), POINTER :: proc

      select TYPE (ker)
      type is (kernelquant)
         call c_f_procpointer(ker%C_FuncBMatVec, proc)
         if (trans == 'N') then  ! note that C_HMatVec takes Nin Nout, instead of takes M,N, so if statement is needed here
            call proc(trans//c_null_char, N, M, num_vect, Vin, Vout, ker%C_QuantApp, a, b)
         else
            call proc(trans//c_null_char, M, N, num_vect, Vin, Vout, ker%C_QuantApp, a, b)
         endif
      end select
   end subroutine Bmatvec_user_C

!>**** C interface of process tree construction
   !> @param nmpi: number of MPIs for one BPACK
   !> @param MPIcomm: MPI communicator from C caller
   !> @param groupmembers: MPI ranks in MPIcomm for one BPACK
   !> @param ptree_Cptr: the structure containing process tree
   subroutine C_BPACK_Createptree(nmpi, groupmembers, MPIcomm, ptree_Cptr) bind(c, name="c_bpack_createptree")
      implicit none
      integer nmpi
      integer MPIcomm
      integer:: groupmembers(*)
      type(c_ptr):: ptree_Cptr
      type(proctree), pointer::ptree

      allocate (ptree)
      call CreatePtree(nmpi, groupmembers, MPIcomm, ptree)
      ptree_Cptr = c_loc(ptree)
   end subroutine C_BPACK_Createptree


   subroutine C_BPACK_Get_Comm(ptree_Cptr, fcomm) bind(c, name="c_bpack_get_comm")
   use iso_c_binding
   implicit none
   type(c_ptr) :: ptree_Cptr
   integer(c_int)     :: fcomm
   type(proctree), pointer :: ptree

   call c_f_pointer(ptree_Cptr, ptree)
   fcomm = ptree%Comm
   end subroutine C_BPACK_Get_Comm

!>**** C interface of initializing statistics
   !> @param stats_Cptr: the structure containing statistics
   subroutine C_BPACK_Createstats(stats_Cptr) bind(c, name="c_bpack_createstats")
      implicit none
      type(c_ptr), intent(out) :: stats_Cptr
      type(Hstat), pointer::stats

      allocate (stats)
      !>**** initialize statistics variables
      call InitStat(stats)
      stats_Cptr = c_loc(stats)

   end subroutine C_BPACK_Createstats

!>**** C interface of getting one entry in stats
   !> @param stats_Cptr: the structure containing stats
   !> @param nam: name of the stats
   !> @param val_d: value of the stats
   subroutine C_BPACK_Getstats(stats_Cptr, nam, val_d) bind(c, name="c_bpack_getstats")
      implicit none
      real(kind=8)::val_d
      character(kind=c_char, len=1) :: nam(*)
      character(kind=c_char) :: tmpc
      type(c_ptr) :: stats_Cptr
      type(Hstat), pointer::stats
      ! character::nam(:)
      ! type(c_ptr),value :: val_Cptr
      ! integer,pointer::val_i
      ! real(kind=8),pointer::val_d
      integer strlen
      character(len=:), allocatable :: str
      integer valid_opt

      valid_opt = 0
      strlen = 1
      tmpc=nam(strlen)
      do while (tmpc /= c_null_char)
         strlen = strlen + 1
         tmpc=nam(strlen)
      enddo
      strlen = strlen - 1
      allocate (character(len=strlen) :: str)
      str = transfer(nam(1:strlen), str)

      call c_f_pointer(stats_Cptr, stats)

      if (trim(str) == 'Time_Fill') then
         val_d = stats%Time_Fill
         valid_opt = 1
      endif
      if (trim(str) == 'Time_Entry') then
         val_d = stats%Time_Entry
         valid_opt = 1
      endif
      if (trim(str) == 'Time_Factor') then
         val_d = stats%Time_Factor
         valid_opt = 1
      endif
      if (trim(str) == 'Time_Solve') then
         val_d = stats%Time_Sol
         valid_opt = 1
      endif
      if (trim(str) == 'Time_Sblock') then
         val_d = stats%Time_Sblock
         valid_opt = 1
      endif
      if (trim(str) == 'Time_Inv') then
         val_d = stats%Time_Inv
         valid_opt = 1
      endif
      if (trim(str) == 'Time_SMW') then
         val_d = stats%Time_SMW
         valid_opt = 1
      endif
      if (trim(str) == 'Time_PartialUpdate') then
         val_d = stats%Time_PartialUpdate
         valid_opt = 1
      endif
      if (trim(str) == 'Time_RedistB') then
         val_d = stats%Time_RedistB
         valid_opt = 1
      endif
      if (trim(str) == 'Time_RedistV') then
         val_d = stats%Time_RedistV
         valid_opt = 1
      endif
      if (trim(str) == 'Time_BLK_MVP') then
         val_d = stats%Time_BLK_MVP
         valid_opt = 1
      endif
      if (trim(str) == 'Time_C_Mult') then
         val_d = stats%Time_C_Mult
         valid_opt = 1
      endif
      if (trim(str) == 'Time_C_Mult_Wrapper') then
         val_d = stats%Time_C_Mult_Wrapper
         valid_opt = 1
      endif
      if (trim(str) == 'Time_C_Extract') then
         val_d = stats%Time_C_Extract
         valid_opt = 1
      endif
      if (trim(str) == 'Time_Entry_Traverse') then
         val_d = stats%Time_Entry_Traverse
         valid_opt = 1
      endif
      if (trim(str) == 'Time_Entry_BF') then
         val_d = stats%Time_Entry_BF
         valid_opt = 1
      endif
      if (trim(str) == 'Time_Entry_Comm') then
         val_d = stats%Time_Entry_Comm
         valid_opt = 1
      endif
      if (trim(str) == 'Time_Direct_LU') then
         val_d = stats%Time_Direct_LU
         valid_opt = 1
      endif
      if (trim(str) == 'Time_Add_Multiply') then
         val_d = stats%Time_Add_Multiply
         valid_opt = 1
      endif
      if (trim(str) == 'Time_Multiply') then
         val_d = stats%Time_Multiply
         valid_opt = 1
      endif
      if (trim(str) == 'Time_XLUM') then
         val_d = stats%Time_XLUM
         valid_opt = 1
      endif
      if (trim(str) == 'Time_Split') then
         val_d = stats%Time_Split
         valid_opt = 1
      endif
      if (trim(str) == 'Time_Comm') then
         val_d = stats%Time_Comm
         valid_opt = 1
      endif
      if (trim(str) == 'Time_Idle') then
         val_d = stats%Time_Idle
         valid_opt = 1
      endif

      if (trim(str) == 'Flop_Fill') then
         val_d = stats%Flop_Fill
         valid_opt = 1
      endif
      if (trim(str) == 'Flop_Factor') then
         val_d = stats%Flop_Factor
         valid_opt = 1
      endif
      if (trim(str) == 'Flop_Solve') then
         val_d = stats%Flop_Sol
         valid_opt = 1
      endif
      if (trim(str) == 'Flop_C_Mult') then
         val_d = stats%Flop_C_Mult
         valid_opt = 1
      endif
      if (trim(str) == 'Time_BF_MVP_Gemm') then
         val_d = stats%Time_BF_MVP_Gemm
         valid_opt = 1
      endif
      if (trim(str) == 'Time_BF_MVP_Gemm_Leaf') then
         val_d = stats%Time_BF_MVP_Gemm_Leaf
         valid_opt = 1
      endif
      if (trim(str) == 'Time_BF_MVP_Gemm_Kernel') then
         val_d = stats%Time_BF_MVP_Gemm_Kernel
         valid_opt = 1
      endif
      if (trim(str) == 'Time_BF_MVP_Exchange') then
         val_d = stats%Time_BF_MVP_Exchange
         valid_opt = 1
      endif
      if (trim(str) == 'Time_BF_MVP_All2All') then
         val_d = stats%Time_BF_MVP_All2All
         valid_opt = 1
      endif
      if (trim(str) == 'Time_BF_MVP_Other') then
         val_d = stats%Time_BF_MVP_Other
         valid_opt = 1
      endif
      if (trim(str) == 'Flop_BF_MVP_Gemm_Leaf') then
         val_d = stats%Flop_BF_MVP_Gemm_Leaf
         valid_opt = 1
      endif
      if (trim(str) == 'Flop_BF_MVP_Gemm_Kernel') then
         val_d = stats%Flop_BF_MVP_Gemm_Kernel
         valid_opt = 1
      endif
      if (trim(str) == 'Cnt_Extract_Gemm') then
         val_d = stats%Cnt_Extract_Gemm
         valid_opt = 1
      endif
      if (trim(str) == 'Time_Extract_Gemm') then
         val_d = stats%Time_Extract_Gemm
         valid_opt = 1
      endif
      if (trim(str) == 'Flop_C_Extract') then
         val_d = stats%Flop_C_Extract
         valid_opt = 1
      endif
      !>**** the sketching construction's own timers (BF_randomized): the
      !> sampling (the random vectors and the caller's matvec), the levels'
      !> reconstruction from the samples, and of that the per-block algebra,
      !> summed over the threads that ran it
      if (trim(str) == 'Time_Random_Sample') then
         val_d = stats%Time_random(2)
         valid_opt = 1
      endif
      if (trim(str) == 'Time_Random_Resolve') then
         val_d = stats%Time_random(3)
         valid_opt = 1
      endif
      if (trim(str) == 'Time_Random_OneBlock') then
         val_d = stats%Time_random(5)
         valid_opt = 1
      endif
      if (trim(str) == 'Time_GPU_Warmup') then
         val_d = stats%Time_GPU_Warmup
         valid_opt = 1
      endif

      if (trim(str) == 'Mem_Factor') then
         val_d = stats%Mem_Factor
         valid_opt = 1
      endif
      if (trim(str) == 'Mem_Fill') then
         val_d = stats%Mem_Fill
         valid_opt = 1
      endif
      if (trim(str) == 'Mem_Sblock') then
         val_d = stats%Mem_Sblock
         valid_opt = 1
      endif
      if (trim(str) == 'Mem_SMW') then
         val_d = stats%Mem_SMW
         valid_opt = 1
      endif
      if (trim(str) == 'Mem_Direct_inv') then
         val_d = stats%Mem_Direct_inv
         valid_opt = 1
      endif
      if (trim(str) == 'Mem_Direct_for') then
         val_d = stats%Mem_Direct_for
         valid_opt = 1
      endif
      if (trim(str) == 'Mem_int_vec') then
         val_d = stats%Mem_int_vec
         valid_opt = 1
      endif
      if (trim(str) == 'Mem_Comp_for') then
         val_d = stats%Mem_Comp_for
         valid_opt = 1
      endif
      if (trim(str) == 'Mem_Peak') then
         val_d = stats%Mem_Peak
         valid_opt = 1
      endif
      if (trim(str) == 'Rank_max_Constr') then
         if (allocated(stats%rankmax_of_level_global)) then
            val_d = dble(maxval(stats%rankmax_of_level_global))
         else
            val_d = 0d0
         endif
         valid_opt = 1
      endif
      if (trim(str) == 'Rank_max') then
         val_d = dble(maxval(stats%rankmax_of_level_global))
         if(allocated(stats%rankmax_of_level_global_factor))val_d = NINT(max(dble(val_d),dble(maxval(stats%rankmax_of_level_global_factor))))
         valid_opt = 1
      endif

      if (valid_opt == 0) write (*, *) 'invalid BPACK stats: '//trim(str)

      deallocate (str)

   end subroutine C_BPACK_Getstats

   subroutine C_BPACK_Setstats(stats_Cptr, nam, val_d) bind(c, name="c_bpack_setstats")
      implicit none
      real(kind=8)::val_d
      character(kind=c_char, len=1) :: nam(*)
      character(kind=c_char) :: tmpc
      type(c_ptr) :: stats_Cptr
      type(Hstat), pointer::stats
      ! character::nam(:)
      ! type(c_ptr),value :: val_Cptr
      ! integer,pointer::val_i
      ! real(kind=8),pointer::val_d
      integer strlen
      character(len=:), allocatable :: str
      integer valid_opt

      valid_opt = 0
      strlen = 1
      tmpc=nam(strlen)
      do while (tmpc /= c_null_char)
         strlen = strlen + 1
         tmpc=nam(strlen)
      enddo
      strlen = strlen - 1
      allocate (character(len=strlen) :: str)
      str = transfer(nam(1:strlen), str)

      call c_f_pointer(stats_Cptr, stats)


      if (trim(str) == 'Time_Fill') then
         stats%Time_Fill = val_d
         valid_opt = 1
      endif
      if (trim(str) == 'Time_Entry') then
         stats%Time_Entry = val_d
         valid_opt = 1
      endif
      if (trim(str) == 'Time_Factor') then
         stats%Time_Factor = val_d
         valid_opt = 1
      endif
      if (trim(str) == 'Time_Solve') then
         stats%Time_Sol = val_d
         valid_opt = 1
      endif
      if (trim(str) == 'Time_Sblock') then
         stats%Time_Sblock = val_d
         valid_opt = 1
      endif
      if (trim(str) == 'Time_Inv') then
         stats%Time_Inv = val_d
         valid_opt = 1
      endif
      if (trim(str) == 'Time_SMW') then
         stats%Time_SMW = val_d
         valid_opt = 1
      endif
      if (trim(str) == 'Time_PartialUpdate') then
         stats%Time_PartialUpdate = val_d
         valid_opt = 1
      endif
      if (trim(str) == 'Time_RedistB') then
         stats%Time_RedistB = val_d
         valid_opt = 1
      endif
      if (trim(str) == 'Time_RedistV') then
         stats%Time_RedistV = val_d
         valid_opt = 1
      endif
      if (trim(str) == 'Time_BLK_MVP') then
         stats%Time_BLK_MVP = val_d
         valid_opt = 1
      endif
      if (trim(str) == 'Time_C_Mult') then
         stats%Time_C_Mult = val_d
         valid_opt = 1
      endif
      if (trim(str) == 'Time_C_Mult_Wrapper') then
         stats%Time_C_Mult_Wrapper = val_d
         valid_opt = 1
      endif
      if (trim(str) == 'Time_C_Extract') then
         stats%Time_C_Extract = val_d
         valid_opt = 1
      endif
      if (trim(str) == 'Time_Entry_Traverse') then
         stats%Time_Entry_Traverse = val_d
         valid_opt = 1
      endif
      if (trim(str) == 'Time_Entry_BF') then
         stats%Time_Entry_BF = val_d
         valid_opt = 1
      endif
      if (trim(str) == 'Time_Entry_Comm') then
         stats%Time_Entry_Comm = val_d
         valid_opt = 1
      endif
      if (trim(str) == 'Time_Direct_LU') then
         stats%Time_Direct_LU = val_d
         valid_opt = 1
      endif
      if (trim(str) == 'Time_Add_Multiply') then
         stats%Time_Add_Multiply = val_d
         valid_opt = 1
      endif
      if (trim(str) == 'Time_Multiply') then
         stats%Time_Multiply = val_d
         valid_opt = 1
      endif
      if (trim(str) == 'Time_XLUM') then
         stats%Time_XLUM = val_d
         valid_opt = 1
      endif
      if (trim(str) == 'Time_Split') then
         stats%Time_Split = val_d
         valid_opt = 1
      endif
      if (trim(str) == 'Time_Comm') then
         stats%Time_Comm = val_d
         valid_opt = 1
      endif
      if (trim(str) == 'Time_Idle') then
         stats%Time_Idle = val_d
         valid_opt = 1
      endif

      if (trim(str) == 'Flop_Fill') then
         stats%Flop_Fill = val_d
         valid_opt = 1
      endif
      if (trim(str) == 'Flop_Factor') then
         stats%Flop_Factor = val_d
         valid_opt = 1
      endif
      if (trim(str) == 'Flop_Solve') then
         stats%Flop_Sol = val_d
         valid_opt = 1
      endif
      if (trim(str) == 'Flop_C_Mult') then
         stats%Flop_C_Mult = val_d
         valid_opt = 1
      endif
      if (trim(str) == 'Flop_C_Extract') then
         stats%Flop_C_Extract = val_d
         valid_opt = 1
      endif

      if (trim(str) == 'Mem_Factor') then
         stats%Mem_Factor = val_d
         valid_opt = 1
      endif
      if (trim(str) == 'Mem_Fill') then
         stats%Mem_Fill = val_d
         valid_opt = 1
      endif
      if (trim(str) == 'Mem_Sblock') then
         stats%Mem_Sblock = val_d
         valid_opt = 1
      endif
      if (trim(str) == 'Mem_SMW') then
         stats%Mem_SMW = val_d
         valid_opt = 1
      endif
      if (trim(str) == 'Mem_Direct_inv') then
         stats%Mem_Direct_inv = val_d
         valid_opt = 1
      endif
      if (trim(str) == 'Mem_Direct_for') then
         stats%Mem_Direct_for = val_d
         valid_opt = 1
      endif
      if (trim(str) == 'Mem_int_vec') then
         stats%Mem_int_vec = val_d
         valid_opt = 1
      endif
      if (trim(str) == 'Mem_Comp_for') then
         stats%Mem_Comp_for = val_d
         valid_opt = 1
      endif
      if (trim(str) == 'Mem_Peak') then
         stats%Mem_Peak = val_d
         valid_opt = 1
      endif

      if (trim(str) == 'Rank_max_Constr') then
         if (.not. allocated(stats%rankmax_of_level_global)) allocate(stats%rankmax_of_level_global(0:0))
         stats%rankmax_of_level_global = nint(val_d)
         valid_opt = 1
      endif
      if (trim(str) == 'Rank_max') then
         if (.not. allocated(stats%rankmax_of_level_global))        allocate(stats%rankmax_of_level_global(0:0))
         if (.not. allocated(stats%rankmax_of_level_global_factor)) allocate(stats%rankmax_of_level_global_factor(0:0))
         stats%rankmax_of_level_global        = 0
         stats%rankmax_of_level_global_factor = nint(val_d)
         valid_opt = 1
      endif

      if (valid_opt == 0) write (*, *) 'invalid BPACK stats: '//trim(str)

      deallocate (str)

   end subroutine C_BPACK_Setstats


!>**** C interface of printing statistics
   !> @param stats_Cptr: the structure containing statistics
   !> @param ptree_Cptr: the structure containing process tree
   subroutine C_BPACK_Printstats(stats_Cptr, ptree_Cptr) bind(c, name="c_bpack_printstats")
      implicit none
      type(c_ptr) :: stats_Cptr
      type(c_ptr) :: ptree_Cptr
      type(Hstat), pointer::stats
      type(proctree), pointer::ptree

      call c_f_pointer(stats_Cptr, stats)
      call c_f_pointer(ptree_Cptr, ptree)
      !>**** print statistics variables
      call PrintStat(stats, ptree)

   end subroutine C_BPACK_Printstats

!>**** C interface of printing the structure, size, and memory of each admissible block of the hierarchical matrix
   !> @param stats_Cptr: the structure containing statistics
   !> @param ptree_Cptr: the structure containing process tree
   !> @param bmat_Cptr: the structure containing the hierarchical matrix
   !> @param option_Cptr: the structure containing option
   !> @param inverse: 0 (printing the forward matrix) or 1 (printing the inverse matrix)
   subroutine C_BPACK_PrintStructure(bmat_Cptr,inverse, option_Cptr, stats_Cptr, ptree_Cptr) bind(c, name="c_bpack_printstructure")
      implicit none
      type(c_ptr) :: stats_Cptr
      type(c_ptr) :: ptree_Cptr
      type(c_ptr) :: bmat_Cptr
      type(c_ptr) :: option_Cptr

      type(Hoption), pointer::option
      type(Bmatrix), pointer::bmat
      type(Hstat), pointer::stats
      type(proctree), pointer::ptree
      integer inverse

      call c_f_pointer(stats_Cptr, stats)
      call c_f_pointer(ptree_Cptr, ptree)
      call c_f_pointer(bmat_Cptr, bmat)
      call c_f_pointer(option_Cptr, option)
      !>**** print statistics variables
      call BPACK_PrintStructure(bmat, inverse, option, stats, ptree)

   end subroutine C_BPACK_PrintStructure

!>**** C interface of initializing option
   !> @param option_Cptr: the structure containing option
   subroutine C_BPACK_Createoption(option_Cptr) bind(c, name="c_bpack_createoption")
      implicit none
      type(c_ptr) :: option_Cptr
      type(Hoption), pointer::option

      allocate (option)
      !>**** set default BPACK options
      call SetDefaultOptions(option)

      option_Cptr = c_loc(option)

   end subroutine C_BPACK_Createoption

!>**** C interface of copy option
   !> @param option_Cptr: the structure containing option
   !> @param option_Cptr1: the structure containing option
   subroutine C_BPACK_Copyoption(option_Cptr, option_Cptr1) bind(c, name="c_bpack_copyoption")
      implicit none
      type(c_ptr) :: option_Cptr, option_Cptr1
      type(Hoption), pointer::option, option1

      call c_f_pointer(option_Cptr, option)

      !>****copy BPACK options
      allocate (option1)
      call CopyOptions(option, option1)

      option_Cptr1 = c_loc(option1)

   end subroutine C_BPACK_Copyoption

!>**** C interface of printing option
   !> @param option_Cptr: the structure containing option
   !> @param ptree_Cptr: the structure containing process tree
   subroutine C_BPACK_Printoption(option_Cptr, ptree_Cptr) bind(c, name="c_bpack_printoption")
      implicit none
      type(c_ptr) :: option_Cptr
      type(c_ptr):: ptree_Cptr
      type(Hoption), pointer::option
      type(proctree), pointer::ptree

      call c_f_pointer(option_Cptr, option)
      call c_f_pointer(ptree_Cptr, ptree)
      call PrintOptions(option, ptree)

   end subroutine C_BPACK_Printoption


!>**** C interface of getting one entry in option, always returning double
   !> @param option_Cptr: the structure containing option
   !> @param nam: name of the option
   !> @param val_d: value of the option
   subroutine C_BPACK_Getoption(option_Cptr, nam, val_d) bind(c, name="c_bpack_getoption")
      implicit none
      real(kind=8)::val_d
      character(kind=c_char, len=1) :: nam(*)
      character(kind=c_char) :: tmpc
      type(c_ptr) :: option_Cptr
      type(Hoption), pointer::option
      ! character::nam(:)
      ! type(c_ptr),value :: val_Cptr
      ! integer,pointer::val_i
      ! real(kind=8),pointer::val_d
      integer strlen
      character(len=:), allocatable :: str
      integer valid_opt

      valid_opt = 0
      strlen = 1
      tmpc=nam(strlen)
      do while (tmpc /= c_null_char)
         strlen = strlen + 1
         tmpc=nam(strlen)
      enddo
      strlen = strlen - 1
      allocate (character(len=strlen) :: str)
      str = transfer(nam(1:strlen), str)

      call c_f_pointer(option_Cptr, option)

      if (trim(str) == 'n_iter') then
         val_d = option%n_iter
         valid_opt = 1
      endif
      if (trim(str) == 'IR_HODLR') then
         val_d = option%IR_HODLR
         valid_opt = 1
      endif
      if (trim(str) == 'precon') then
         val_d = option%precon
         valid_opt = 1
      endif
      if (trim(str) == 'iter_solver') then
         val_d = option%iter_solver
         valid_opt = 1
      endif
      if (trim(str) == 'gmres_restart') then
         val_d = option%gmres_restart
         valid_opt = 1
      endif
      if (trim(str) == 'xyzsort') then
         val_d = option%xyzsort
         valid_opt = 1
      endif
      if (trim(str) == 'lnoBP') then
         val_d = option%lnoBP
         valid_opt = 1
      endif
      if (trim(str) == 'bp_cnt_lr') then
         val_d = option%bp_cnt_lr
         valid_opt = 1
      endif
      if (trim(str) == 'TwoLayerOnly') then
         val_d = option%TwoLayerOnly
         valid_opt = 1
      endif
      if (trim(str) == 'schulzorder') then
         val_d = option%schulzorder
         valid_opt = 1
      endif
      if (trim(str) == 'schulzhardstart') then
         val_d = option%schulzhardstart
         valid_opt = 1
      endif
      if (trim(str) == 'schulzsplitlevel') then
         val_d = option%schulzsplitlevel
         valid_opt = 1
      endif
      if (trim(str) == 'schulzsplitlevel') then
         val_d = option%schulzsplitlevel
         valid_opt = 1
      endif
      if (trim(str) == 'schulzlevel') then
         val_d = option%schulzlevel
         valid_opt = 1
      endif
      if (trim(str) == 'LRlevel') then
         val_d = option%LRlevel
         valid_opt = 1
      endif
      if (trim(str) == 'sym') then
         val_d = option%sym
         valid_opt = 1
      endif
      if (trim(str) == 'ErrFillFull') then
         val_d = option%ErrFillFull
         valid_opt = 1
      endif
      if (trim(str) == 'BACA_Batch') then
         val_d = option%BACA_Batch
         valid_opt = 1
      endif
      if (trim(str) == 'ErrSol') then
         val_d = option%ErrSol
         valid_opt = 1
      endif
      if (trim(str) == 'nogeo') then
         val_d = option%nogeo
         valid_opt = 1
      endif
      if (trim(str) == 'per_geo') then
         val_d = option%per_geo
         valid_opt = 1
      endif
      if (trim(str) == 'hextralevel') then
         val_d = option%hextralevel
         valid_opt = 1
      endif
      if (trim(str) == 'less_adapt') then
         val_d = option%less_adapt
         valid_opt = 1
      endif
      if (trim(str) == 'RecLR_leaf') then
         val_d = option%RecLR_leaf
         valid_opt = 1
      endif
      if (trim(str) == 'Nmin_leaf') then
         val_d = option%Nmin_leaf
         valid_opt = 1
      endif
      if (trim(str) == 'LR_BLK_NUM') then
         val_d = option%LR_BLK_NUM
         valid_opt = 1
      endif
      if (trim(str) == 'rank0') then
         val_d = option%rank0
         valid_opt = 1
      endif
      if (trim(str) == 'period1') then
         val_d = option%periods(1)
         valid_opt = 1
      endif
      if (trim(str) == 'period2') then
         val_d = option%periods(2)
         valid_opt = 1
      endif
      if (trim(str) == 'period3') then
         val_d = option%periods(3)
         valid_opt = 1
      endif
      if (trim(str) == 'itermax') then
         val_d = option%itermax
         valid_opt = 1
      endif
      if (trim(str) == 'powiter') then
         val_d = option%powiter
         valid_opt = 1
      endif
      if (trim(str) == 'ILU') then
         val_d = option%ILU
         valid_opt = 1
      endif
      if (trim(str) == 'Nbundle') then
         val_d = option%Nbundle
         valid_opt = 1
      endif
      if (trim(str) == 'format') then
         val_d = option%format
         valid_opt = 1
      endif
      if (trim(str) == 'verbosity') then
         val_d = option%verbosity
         valid_opt = 1
      endif
      if (trim(str) == 'rmax') then
         val_d = option%rmax
         valid_opt = 1
      endif
      if (trim(str) == 'forwardN15flag') then
         val_d = option%forwardN15flag
         valid_opt = 1
      endif
      if (trim(str) == 'fastsample_tensor') then
         val_d = option%fastsample_tensor
         valid_opt = 1
      endif
      if (trim(str) == 'trans_invariant') then
         val_d = option%trans_invariant
         valid_opt = 1
      endif
      if (trim(str) == 'htensor_mvp_level_batch') then
         val_d = option%htensor_mvp_level_batch
         valid_opt = 1
      endif
      if (trim(str) == 'pat_comp') then
         val_d = option%pat_comp
         valid_opt = 1
      endif
      if (trim(str) == 'elem_extract') then
         val_d = option%elem_extract
         valid_opt = 1
      endif
      if (trim(str) == 'knn') then
         val_d = option%knn
         valid_opt = 1
      endif
      if (trim(str) == 'use_zfp') then
         val_d = option%use_zfp
         valid_opt = 1
      endif
      if (trim(str) == 'use_fft_circulant') then
         val_d = option%use_fft_circulant
         valid_opt = 1
      endif
      if (trim(str) == 'fftw_plan_mode' .or. trim(str) == 'fft_plan_mode') then
         val_d = option%fftw_plan_mode
         valid_opt = 1
      endif
      if (trim(str) == 'use_parsec') then
         val_d = option%use_parsec
         valid_opt = 1
      endif
      if (trim(str) == 'use_qtt') then
         val_d = option%use_qtt
         valid_opt = 1
      endif
      if (trim(str) == 'cpp') then
         val_d = option%cpp
         valid_opt = 1
      endif
      if (trim(str) == 'tol_comp') then
         val_d = option%tol_comp
         valid_opt = 1
      endif
      if (trim(str) == 'tol_Rdetect') then
         val_d = option%tol_Rdetect
         valid_opt = 1
      endif
      if (trim(str) == 'tol_LS') then
         val_d = option%tol_LS
         valid_opt = 1
      endif
      if (trim(str) == 'jitter') then
         val_d = option%jitter
         valid_opt = 1
      endif
      if (trim(str) == 'tol_itersol') then
         val_d = option%tol_itersol
         valid_opt = 1
      endif
      if (trim(str) == 'tol_rand') then
         val_d = option%tol_rand
         valid_opt = 1
      endif
      if (trim(str) == 'touch_para') then
         val_d = option%touch_para
         valid_opt = 1
      endif
      if (trim(str) == 'rankrate') then
         val_d = option%rankrate
         valid_opt = 1
      endif
      if (trim(str) == 'near_para') then
         val_d = option%near_para
         valid_opt = 1
      endif
      if (trim(str) == 'knn_near_para') then
         val_d = option%knn_near_para
         valid_opt = 1
      endif
      if (trim(str) == 'sample_para') then
         val_d = option%sample_para
         valid_opt = 1
      endif
      if (trim(str) == 'sample_para_outer') then
         val_d = option%sample_para_outer
         valid_opt = 1
      endif
      if (trim(str) == 'reduction_threshold') then
         val_d = option%reduction_threshold
         valid_opt = 1
      endif
      if (trim(str) == 'CA_level' .or. trim(str) == 'ca_level') then
         val_d = option%CA_level
         valid_opt = 1
      endif
      if (trim(str) == 'H2_unstructured' .or. trim(str) == 'h2_unstructured') then
         val_d = option%H2_unstructured
         valid_opt = 1
      endif
      if (trim(str) == 'H2_use_sketch' .or. trim(str) == 'h2_use_sketch') then
         val_d = option%H2_use_sketch
         valid_opt = 1
      endif
      if (trim(str) == 'H2_lazy_schur' .or. trim(str) == 'h2_lazy_schur') then
         val_d = option%H2_lazy_schur
         valid_opt = 1
      endif
      if (trim(str) == 'H2_compress_factors' .or. trim(str) == 'h2_compress_factors') then
         val_d = option%H2_compress_factors
         valid_opt = 1
      endif
      if (trim(str) == 'H2_GEMM_split' .or. trim(str) == 'h2_gemm_split') then
         val_d = option%H2_GEMM_split
         valid_opt = 1
      endif
      if (trim(str) == 'H2_XRR_factor' .or. trim(str) == 'h2_xrr_factor') then
         val_d = option%H2_XRR_factor
         valid_opt = 1
      endif
      if (trim(str) == 'H2_use_gpu' .or. trim(str) == 'h2_use_gpu') then
         val_d = option%H2_use_gpu
         valid_opt = 1
      endif
      if (trim(str) == 'HODLR_use_gpu' .or. trim(str) == 'hodlr_use_gpu') then
         val_d = option%HODLR_use_gpu
         valid_opt = 1
      endif
      if (trim(str) == 'HODLR_gpu_pieces' .or. trim(str) == 'hodlr_gpu_pieces') then
         val_d = option%HODLR_gpu_pieces
         valid_opt = 1
      endif
      if (trim(str) == 'H2_CA_staged_halo' .or. trim(str) == 'h2_ca_staged_halo') then
         val_d = option%H2_CA_staged_halo
         valid_opt = 1
      endif
      if (trim(str) == 'H2_CA_owner_component' .or. trim(str) == 'h2_ca_owner_component') then
         val_d = option%H2_CA_owner_component
         valid_opt = 1
      endif
      if (trim(str) == 'H2_CA_pack_shared' .or. trim(str) == 'h2_ca_pack_shared') then
         val_d = option%H2_CA_pack_shared
         valid_opt = 1
      endif
      if (trim(str) == 'H2_CA_solve' .or. trim(str) == 'h2_ca_solve') then
         val_d = option%H2_CA_solve
         valid_opt = 1
      endif
      if (trim(str) == 'H2_CA_owner_serial' .or. trim(str) == 'h2_ca_owner_serial') then
         val_d = option%H2_CA_owner_serial
         valid_opt = 1
      endif
      if (trim(str) == 'H2_ID_radius' .or. trim(str) == 'h2_id_radius') then
         val_d = option%H2_ID_radius
         valid_opt = 1
      endif
      if (trim(str) == 'H2_ID_proxy' .or. trim(str) == 'h2_id_proxy') then
         val_d = option%H2_ID_proxy
         valid_opt = 1
      endif
      if (trim(str) == 'H2_ID_proxy_points' .or. trim(str) == 'h2_id_proxy_points') then
         val_d = option%H2_ID_proxy_points
         valid_opt = 1
      endif
      if (trim(str) == 'H2_s_op' .or. trim(str) == 'h2_s_op') then
         val_d = option%H2_s_op
         valid_opt = 1
      endif
      if (trim(str) == 'H2_partial' .or. trim(str) == 'h2_partial') then
         val_d = option%H2_partial
         valid_opt = 1
      endif
      if (trim(str) == 'H2_partial_extract' .or. trim(str) == 'h2_partial_extract') then
         val_d = option%H2_partial_extract
         valid_opt = 1
      endif
      if (trim(str) == 'H2_extract' .or. trim(str) == 'h2_extract') then
         val_d = option%H2_extract
         valid_opt = 1
      endif

      if (valid_opt == 0) write (*, *) 'invalid BPACK option: '//trim(str)
      deallocate (str)

   end subroutine C_BPACK_Getoption


!>**** C interface of set one entry in option
   !> @param option_Cptr: the structure containing option
   !> @param nam: name of the option
   !> @param val_Cptr: value of the option
   subroutine C_BPACK_Setoption(option_Cptr, nam, val_Cptr) bind(c, name="c_bpack_setoption")
      implicit none
      type(c_ptr) :: option_Cptr
      character(kind=c_char, len=1) :: nam(*)
      type(Hoption), pointer::option
      ! character::nam(:)
      type(c_ptr), value :: val_Cptr
      integer, pointer::val_i
      real(kind=8), pointer::val_d
      integer strlen
      character(len=:), allocatable :: str
      integer valid_opt

      valid_opt = 0
      strlen = 1
      do while (nam(strlen) /= c_null_char)
         strlen = strlen + 1
      enddo
      strlen = strlen - 1
      allocate (character(len=strlen) :: str)
      str = transfer(nam(1:strlen), str)

      call c_f_pointer(option_Cptr, option)

!>**** integer parameters
      if (trim(str) == 'n_iter') then
         call c_f_pointer(val_Cptr, val_i)
         option%n_iter = val_i
         valid_opt = 1
      endif
      if (trim(str) == 'IR_HODLR') then
         call c_f_pointer(val_Cptr, val_i)
         option%IR_HODLR = val_i
         valid_opt = 1
      endif
      if (trim(str) == 'precon') then
         call c_f_pointer(val_Cptr, val_i)
         option%precon = val_i
         valid_opt = 1
      endif
      if (trim(str) == 'iter_solver') then
         call c_f_pointer(val_Cptr, val_i)
         option%iter_solver = val_i
         valid_opt = 1
      endif
      if (trim(str) == 'gmres_restart') then
         call c_f_pointer(val_Cptr, val_i)
         option%gmres_restart = val_i
         valid_opt = 1
      endif
      if (trim(str) == 'xyzsort') then
         call c_f_pointer(val_Cptr, val_i)
         option%xyzsort = val_i
         valid_opt = 1
      endif
      if (trim(str) == 'lnobp' .or. trim(str) == 'lnoBP') then
         call c_f_pointer(val_Cptr, val_i)
         option%lnoBP = val_i
         valid_opt = 1
      endif
      if (trim(str) == 'bp_cnt_lr') then
         call c_f_pointer(val_Cptr, val_i)
         option%bp_cnt_lr = val_i
         valid_opt = 1
      endif
      if (trim(str) == 'twolayeronly' .or. trim(str) == 'TwoLayerOnly') then
         call c_f_pointer(val_Cptr, val_i)
         option%TwoLayerOnly = val_i
         valid_opt = 1
      endif
      if (trim(str) == 'schulzorder') then
         call c_f_pointer(val_Cptr, val_i)
         option%schulzorder = val_i
         valid_opt = 1
      endif
      if (trim(str) == 'schulzhardstart') then
         call c_f_pointer(val_Cptr, val_i)
         option%schulzhardstart = val_i
         valid_opt = 1
      endif
      if (trim(str) == 'schulzsplitlevel') then
         call c_f_pointer(val_Cptr, val_i)
         option%schulzsplitlevel = val_i
         valid_opt = 1
      endif
      if (trim(str) == 'schulzlevel') then
         call c_f_pointer(val_Cptr, val_i)
         option%schulzlevel = val_i
         valid_opt = 1
      endif
      if (trim(str) == 'lrlevel' .or. trim(str) == 'LRlevel') then
         call c_f_pointer(val_Cptr, val_i)
         option%LRlevel = val_i
         valid_opt = 1
      endif
      if (trim(str) == 'sym') then
         call c_f_pointer(val_Cptr, val_i)
         option%sym = val_i
         valid_opt = 1
      endif
      if (trim(str) == 'errfillfull' .or. trim(str) == 'ErrFillFull') then
         call c_f_pointer(val_Cptr, val_i)
         option%ErrFillFull = val_i
         valid_opt = 1
      endif
      if (trim(str) == 'baca_batch' .or. trim(str) == 'BACA_Batch') then
         call c_f_pointer(val_Cptr, val_i)
         option%BACA_Batch = val_i
         valid_opt = 1
      endif
      if (trim(str) == 'errsol' .or. trim(str) == 'ErrSol') then
         call c_f_pointer(val_Cptr, val_i)
         option%ErrSol = val_i
         valid_opt = 1
      endif
      if (trim(str) == 'nogeo') then
         call c_f_pointer(val_Cptr, val_i)
         option%nogeo = val_i
         valid_opt = 1
      endif
      if (trim(str) == 'per_geo') then
         call c_f_pointer(val_Cptr, val_i)
         option%per_geo = val_i
         valid_opt = 1
      endif
      if (trim(str) == 'hextralevel') then
         call c_f_pointer(val_Cptr, val_i)
         option%hextralevel = val_i
         valid_opt = 1
      endif
      if (trim(str) == 'less_adapt') then
         call c_f_pointer(val_Cptr, val_i)
         option%less_adapt = val_i
         valid_opt = 1
      endif
      if (trim(str) == 'reclr_leaf' .or. trim(str) == 'RecLR_leaf') then
         call c_f_pointer(val_Cptr, val_i)
         option%RecLR_leaf = val_i
         valid_opt = 1
      endif
      if (trim(str) == 'nmin_leaf' .or. trim(str) == 'Nmin_leaf') then
         call c_f_pointer(val_Cptr, val_i)
         option%Nmin_leaf = val_i
         valid_opt = 1
      endif
      if (trim(str) == 'lr_blk_num' .or. trim(str) == 'LR_BLK_NUM') then
         call c_f_pointer(val_Cptr, val_i)
         option%LR_BLK_NUM = val_i
         valid_opt = 1
      endif
      if (trim(str) == 'rank0') then
         call c_f_pointer(val_Cptr, val_i)
         option%rank0 = val_i
         valid_opt = 1
      endif
      if (trim(str) == 'itermax') then
         call c_f_pointer(val_Cptr, val_i)
         option%itermax = val_i
         valid_opt = 1
      endif
      if (trim(str) == 'powiter') then
         call c_f_pointer(val_Cptr, val_i)
         option%powiter = val_i
         valid_opt = 1
      endif
      if (trim(str) == 'ilu' .or. trim(str) == 'ILU') then
         call c_f_pointer(val_Cptr, val_i)
         option%ILU = val_i
         valid_opt = 1
      endif
      if (trim(str) == 'nbundle' .or. trim(str) == 'Nbundle') then
         call c_f_pointer(val_Cptr, val_i)
         option%Nbundle = val_i
         valid_opt = 1
      endif
      if (trim(str) == 'format') then
         call c_f_pointer(val_Cptr, val_i)
         option%format = val_i
         valid_opt = 1
      endif
      if (trim(str) == 'verbosity') then
         call c_f_pointer(val_Cptr, val_i)
         option%verbosity = val_i
         valid_opt = 1
      endif
      if (trim(str) == 'rmax') then
         call c_f_pointer(val_Cptr, val_i)
         option%rmax = val_i
         valid_opt = 1
      endif
      if (trim(str) == 'forwardN15flag') then
         call c_f_pointer(val_Cptr, val_i)
         option%forwardN15flag = val_i
         valid_opt = 1
      endif
      if (trim(str) == 'fastsample_tensor') then
         call c_f_pointer(val_Cptr, val_i)
         option%fastsample_tensor = val_i
         valid_opt = 1
      endif
      if (trim(str) == 'trans_invariant') then
         call c_f_pointer(val_Cptr, val_i)
         option%trans_invariant = val_i
         valid_opt = 1
      endif
      if (trim(str) == 'htensor_mvp_level_batch') then
         call c_f_pointer(val_Cptr, val_i)
         option%htensor_mvp_level_batch = val_i
         valid_opt = 1
      endif

      if (trim(str) == 'pat_comp') then
         call c_f_pointer(val_Cptr, val_i)
         option%pat_comp = val_i
         valid_opt = 1
      endif

      if (trim(str) == 'elem_extract') then
         call c_f_pointer(val_Cptr, val_i)
         option%elem_extract = val_i
         valid_opt = 1
      endif

      if (trim(str) == 'knn') then
         call c_f_pointer(val_Cptr, val_i)
         option%knn = val_i
         valid_opt = 1
      endif

      if (trim(str) == 'cpp') then
         call c_f_pointer(val_Cptr, val_i)
         option%cpp = val_i
         valid_opt = 1
      endif

      if (trim(str) == 'use_zfp') then
         call c_f_pointer(val_Cptr, val_i)
         option%use_zfp = val_i
         valid_opt = 1
      endif
      if (trim(str) == 'use_fft_circulant') then
         call c_f_pointer(val_Cptr, val_i)
         option%use_fft_circulant = val_i
         valid_opt = 1
      endif
      if (trim(str) == 'fftw_plan_mode' .or. trim(str) == 'fft_plan_mode') then
         call c_f_pointer(val_Cptr, val_i)
         option%fftw_plan_mode = val_i
         valid_opt = 1
      endif

      if (trim(str) == 'use_parsec') then
         call c_f_pointer(val_Cptr, val_i)
         option%use_parsec = val_i
         valid_opt = 1
      endif

      if (trim(str) == 'use_qtt') then
         call c_f_pointer(val_Cptr, val_i)
         option%use_qtt = val_i
         valid_opt = 1
      endif

      if (trim(str) == 'reduction_threshold') then
         call c_f_pointer(val_Cptr, val_i)
         option%reduction_threshold = val_i
         valid_opt = 1
      endif
      if (trim(str) == 'CA_level' .or. trim(str) == 'ca_level') then
         call c_f_pointer(val_Cptr, val_i)
         option%CA_level = val_i
         valid_opt = 1
      endif
      if (trim(str) == 'H2_unstructured' .or. trim(str) == 'h2_unstructured') then
         call c_f_pointer(val_Cptr, val_i)
         option%H2_unstructured = val_i
         valid_opt = 1
      endif
      if (trim(str) == 'H2_use_sketch' .or. trim(str) == 'h2_use_sketch') then
         call c_f_pointer(val_Cptr, val_i)
         option%H2_use_sketch = val_i
         valid_opt = 1
      endif
      if (trim(str) == 'H2_lazy_schur' .or. trim(str) == 'h2_lazy_schur') then
         call c_f_pointer(val_Cptr, val_i)
         option%H2_lazy_schur = val_i
         valid_opt = 1
      endif
      if (trim(str) == 'H2_compress_factors' .or. trim(str) == 'h2_compress_factors') then
         call c_f_pointer(val_Cptr, val_i)
         option%H2_compress_factors = val_i
         valid_opt = 1
      endif
      if (trim(str) == 'H2_GEMM_split' .or. trim(str) == 'h2_gemm_split') then
         call c_f_pointer(val_Cptr, val_i)
         option%H2_GEMM_split = val_i
         valid_opt = 1
      endif
      if (trim(str) == 'H2_XRR_factor' .or. trim(str) == 'h2_xrr_factor') then
         call c_f_pointer(val_Cptr, val_i)
         option%H2_XRR_factor = val_i
         valid_opt = 1
      endif
      if (trim(str) == 'H2_use_gpu' .or. trim(str) == 'h2_use_gpu') then
         call c_f_pointer(val_Cptr, val_i)
         option%H2_use_gpu = val_i
         valid_opt = 1
      endif
      if (trim(str) == 'HODLR_use_gpu' .or. trim(str) == 'hodlr_use_gpu') then
         call c_f_pointer(val_Cptr, val_i)
         option%HODLR_use_gpu = val_i
         valid_opt = 1
      endif
      if (trim(str) == 'HODLR_gpu_pieces' .or. trim(str) == 'hodlr_gpu_pieces') then
         call c_f_pointer(val_Cptr, val_i)
         option%HODLR_gpu_pieces = val_i
         valid_opt = 1
      endif
      if (trim(str) == 'H2_CA_staged_halo' .or. trim(str) == 'h2_ca_staged_halo') then
         call c_f_pointer(val_Cptr, val_i)
         option%H2_CA_staged_halo = val_i
         valid_opt = 1
      endif
      if (trim(str) == 'H2_CA_owner_component' .or. trim(str) == 'h2_ca_owner_component') then
         call c_f_pointer(val_Cptr, val_i)
         option%H2_CA_owner_component = val_i
         valid_opt = 1
      endif
      if (trim(str) == 'H2_CA_pack_shared' .or. trim(str) == 'h2_ca_pack_shared') then
         call c_f_pointer(val_Cptr, val_i)
         option%H2_CA_pack_shared = val_i
         valid_opt = 1
      endif
      if (trim(str) == 'H2_CA_solve' .or. trim(str) == 'h2_ca_solve') then
         call c_f_pointer(val_Cptr, val_i)
         option%H2_CA_solve = val_i
         valid_opt = 1
      endif
      if (trim(str) == 'H2_CA_owner_serial' .or. trim(str) == 'h2_ca_owner_serial') then
         call c_f_pointer(val_Cptr, val_i)
         option%H2_CA_owner_serial = val_i
         valid_opt = 1
      endif
      if (trim(str) == 'H2_ID_radius' .or. trim(str) == 'h2_id_radius') then
         call c_f_pointer(val_Cptr, val_i)
         option%H2_ID_radius = val_i
         valid_opt = 1
      endif
      if (trim(str) == 'H2_ID_proxy' .or. trim(str) == 'h2_id_proxy') then
         call c_f_pointer(val_Cptr, val_i)
         option%H2_ID_proxy = val_i
         valid_opt = 1
      endif
      if (trim(str) == 'H2_ID_proxy_points' .or. trim(str) == 'h2_id_proxy_points') then
         call c_f_pointer(val_Cptr, val_i)
         option%H2_ID_proxy_points = val_i
         valid_opt = 1
      endif
      if (trim(str) == 'H2_partial' .or. trim(str) == 'h2_partial') then
         call c_f_pointer(val_Cptr, val_i)
         option%H2_partial = val_i
         valid_opt = 1
      endif
      if (trim(str) == 'H2_partial_extract' .or. trim(str) == 'h2_partial_extract') then
         call c_f_pointer(val_Cptr, val_i)
         option%H2_partial_extract = val_i
         valid_opt = 1
      endif
      if (trim(str) == 'H2_extract' .or. trim(str) == 'h2_extract') then
         call c_f_pointer(val_Cptr, val_i)
         option%H2_extract = val_i
         valid_opt = 1
      endif

      ! if (trim(str) == 'sample_heuristic') then
      !    call c_f_pointer(val_Cptr, val_i)
      !    option%sample_heuristic = val_i
      !    valid_opt = 1
      ! endif

!>**** double parameters
      if (trim(str) == 'tol_comp') then
         call c_f_pointer(val_Cptr, val_d)
         option%tol_comp = val_d
         valid_opt = 1
      endif
      if (trim(str) == 'H2_s_op' .or. trim(str) == 'h2_s_op') then
         call c_f_pointer(val_Cptr, val_d)
         option%H2_s_op = val_d
         valid_opt = 1
      endif
      if (trim(str) == 'tol_rdetect' .or. trim(str) == 'tol_Rdetect') then
         call c_f_pointer(val_Cptr, val_d)
         option%tol_Rdetect = val_d
         valid_opt = 1
      endif
      if (trim(str) == 'tol_ls' .or. trim(str) == 'tol_LS') then
         call c_f_pointer(val_Cptr, val_d)
         option%tol_LS = val_d
         valid_opt = 1
      endif
      if (trim(str) == 'jitter') then
         call c_f_pointer(val_Cptr, val_d)
         option%jitter = val_d
         valid_opt = 1
      endif
      if (trim(str) == 'tol_itersol') then
         call c_f_pointer(val_Cptr, val_d)
         option%tol_itersol = val_d
         valid_opt = 1
      endif
      if (trim(str) == 'tol_rand') then
         call c_f_pointer(val_Cptr, val_d)
         option%tol_rand = val_d
         valid_opt = 1
      endif
      if (trim(str) == 'touch_para') then
         call c_f_pointer(val_Cptr, val_d)
         option%touch_para = val_d
         valid_opt = 1
      endif
      if (trim(str) == 'rankrate') then
         call c_f_pointer(val_Cptr, val_d)
         option%rankrate = val_d
         valid_opt = 1
      endif
      if (trim(str) == 'near_para') then
         call c_f_pointer(val_Cptr, val_d)
         option%near_para = val_d
         valid_opt = 1
      endif
      if (trim(str) == 'knn_near_para') then
         call c_f_pointer(val_Cptr, val_d)
         option%knn_near_para = val_d
         valid_opt = 1
      endif

      if (trim(str) == 'sample_para') then
         call c_f_pointer(val_Cptr, val_d)
         option%sample_para = val_d
         valid_opt = 1
      endif

      if (trim(str) == 'sample_para_outer') then
         call c_f_pointer(val_Cptr, val_d)
         option%sample_para_outer = val_d
         valid_opt = 1
      endif

      if (trim(str) == 'period1') then
         call c_f_pointer(val_Cptr, val_d)
         option%periods(1) = val_d
         valid_opt = 1
      endif

      if (trim(str) == 'period2') then
         call c_f_pointer(val_Cptr, val_d)
         option%periods(2) = val_d
         valid_opt = 1
      endif
      if (trim(str) == 'period3') then
         call c_f_pointer(val_Cptr, val_d)
         option%periods(3) = val_d
         valid_opt = 1
      endif


      if (valid_opt == 0) write (*, *) 'invalid BPACK option: '//trim(str)

      deallocate (str)
      option_Cptr = c_loc(option)

   end subroutine C_BPACK_Setoption












!>**** C interface of matrix construction
   !> @param bmat_Cptr: the structure containing BPACK
   !> @param option_Cptr: the structure containing option
   !> @param stats_Cptr: the structure containing statistics
   !> @param msh_Cptr: the structure containing points and ordering information
   !> @param ker_Cptr: the structure containing kernel quantities
   !> @param ptree_Cptr: the structure containing process tree
   !> @param C_FuncZmn: the C_pointer to user-provided function to sample mn^th entry of the matrix
   !> @param C_FuncZmnBlock: the C_pointer to user-provided function to sample a list of intersections of entries of the matrix
   !> @param C_QuantApp: the C_pointer to user-defined quantities required to for entry evaluation,sampling,distance and compressibility test (in)
   subroutine C_BPACK_Construct_Element_Compute(bmat_Cptr, option_Cptr, stats_Cptr, msh_Cptr, ker_Cptr, ptree_Cptr, C_FuncZmn, C_FuncZmnBlock, C_QuantApp) bind(c, name="c_bpack_construct_element_compute_fortran")
      implicit none

      real(kind=8) para
      real(kind=8) tolerance, h, lam
      integer Primary_block, nn, mm, MyID_old, Maxlevel, give, need
      integer i, j, k, ii, edge, threads_num, nth, Dimn, nmpi, ninc, acam
      integer level
      integer groupm
      type(c_ptr) :: bmat_Cptr
      type(c_ptr) :: option_Cptr
      type(c_ptr) :: stats_Cptr
      type(c_ptr) :: msh_Cptr
      type(c_ptr) :: ker_Cptr
      type(c_ptr) :: ptree_Cptr
      type(c_ptr), intent(in), target :: C_QuantApp
      type(c_funptr), intent(in), value, target :: C_FuncZmn
      type(c_funptr), intent(in), value, target :: C_FuncZmnBlock

      type(Hoption), pointer::option
      type(Hstat), pointer::stats
      type(mesh), pointer::msh
      type(kernelquant), pointer::ker
      type(Bmatrix), pointer::bmat
      type(proctree), pointer::ptree
      integer seed_myid(50)
      integer times(8)
      real(kind=8) t1, t2, x, y, z, r, theta, phi
      character(len=1024)  :: strings

      !>**** allocate BPACK solver structures
      call c_f_pointer(option_Cptr, option)
      call c_f_pointer(stats_Cptr, stats)
      call c_f_pointer(ptree_Cptr, ptree)
      call c_f_pointer(bmat_Cptr, bmat)
      call c_f_pointer(msh_Cptr, msh)
      call c_f_pointer(ker_Cptr, ker)

      !>**** register the user-defined function and type in ker
      ker%C_QuantApp => C_QuantApp
      ker%C_FuncZmn => C_FuncZmn
      ker%C_FuncZmnBlock => C_FuncZmnBlock

      t1 = MPI_Wtime()
      !>**** computation of the construction phase
      call BPACK_construction_Element(bmat, option, stats, msh, ker, ptree)
      ! call BPACK_CheckError(bmat,option,msh,ker,stats,ptree)
      t2 = MPI_Wtime()

      !>**** delete neighours in msh
      if(allocated(msh%nns))then
         call LogMemory(stats, -SIZEOF(msh%nns)/1024.0d3)
         deallocate(msh%nns)
      endif

      !>**** return the C address of BPACK structures to C caller
      bmat_Cptr = c_loc(bmat)
      option_Cptr = c_loc(option)
      stats_Cptr = c_loc(stats)
      msh_Cptr = c_loc(msh)
      ker_Cptr = c_loc(ker)
      ptree_Cptr = c_loc(ptree)

   end subroutine C_BPACK_Construct_Element_Compute



!>**** C interface of tensor construction
   !> @param Ndim: data dimensionality (in)
   !> @param bmat_Cptr: the structure containing the hierarchical tensors
   !> @param option_Cptr: the structure containing option
   !> @param stats_Cptr: the structure containing statistics
   !> @param msh_Cptr: the structure containing points and ordering information
   !> @param ker_Cptr: the structure containing kernel quantities
   !> @param ptree_Cptr: the structure containing process tree
   !> @param C_FuncZmn_MD: the C_pointer to user-provided function to sample mn^th entry of the tensor
   !> @param C_FuncZmnBlock_MD: the C_pointer to user-provided function to sample a list of subtensors
   !> @param C_QuantApp: the C_pointer to user-defined quantities required to for entry evaluation,sampling,distance and compressibility test (in)
   subroutine C_BPACK_MD_Construct_Element_Compute(Ndim,bmat_Cptr, option_Cptr, stats_Cptr, msh_Cptr, ker_Cptr, ptree_Cptr, C_FuncZmn_MD, C_FuncZmnBlock_MD, C_QuantApp) bind(c, name="c_bpack_md_construct_element_compute")
      implicit none

      real(kind=8) para
      real(kind=8) tolerance, h, lam
      integer Primary_block, nn, mm, MyID_old, Maxlevel, give, need
      integer i, j, k, ii, edge, threads_num, nth, Dimn, nmpi, ninc, acam
      integer level,Ndim
      integer groupm
      type(c_ptr) :: bmat_Cptr
      type(c_ptr) :: option_Cptr
      type(c_ptr) :: stats_Cptr
      type(c_ptr) :: msh_Cptr
      type(c_ptr) :: ker_Cptr
      type(c_ptr) :: ptree_Cptr
      type(c_ptr), intent(in), target :: C_QuantApp
      type(c_funptr), intent(in), value, target :: C_FuncZmn_MD
      type(c_funptr), intent(in), value, target :: C_FuncZmnBlock_MD

      type(Hoption), pointer::option
      type(Hstat), pointer::stats
      type(mesh), pointer::msh(:)
      type(kernelquant), pointer::ker
      type(Bmatrix), pointer::bmat
      type(proctree), pointer::ptree
      integer seed_myid(50)
      integer times(8)
      real(kind=8) t1, t2, x, y, z, r, theta, phi
      character(len=1024)  :: strings

      !>**** allocate BPACK solver structures
      call c_f_pointer(option_Cptr, option)
      call c_f_pointer(stats_Cptr, stats)
      call c_f_pointer(ptree_Cptr, ptree)
      call c_f_pointer(bmat_Cptr, bmat)
      call c_f_pointer(msh_Cptr, msh, [Ndim])
      call c_f_pointer(ker_Cptr, ker)

      !>**** register the user-defined function and type in ker
      ker%C_QuantApp => C_QuantApp
      ker%C_FuncZmn_MD => C_FuncZmn_MD
      ker%C_FuncZmnBlock_MD => C_FuncZmnBlock_MD

      t1 = MPI_Wtime()
      !>**** computation of the construction phase
      call BPACK_MD_construction_Element(Ndim, bmat, option, stats, msh, ker, ptree)
      ! call BPACK_CheckError(bmat,option,msh,ker,stats,ptree)
      t2 = MPI_Wtime()

      !>**** delete neighours in msh
      do ii=1,Ndim
      if(allocated(msh(ii)%nns))then
         call LogMemory(stats, -SIZEOF(msh(ii)%nns)/1024.0d3)
         deallocate(msh(ii)%nns)
      endif
      enddo
      !>**** return the C address of BPACK structures to C caller
      bmat_Cptr = c_loc(bmat)
      option_Cptr = c_loc(option)
      stats_Cptr = c_loc(stats)
      msh_Cptr = c_loc(msh(1))
      ker_Cptr = c_loc(ker)
      ptree_Cptr = c_loc(ptree)

   end subroutine C_BPACK_MD_Construct_Element_Compute






!>**** C interface of matrix construction via entry evaluation
   !> @param N: matrix size (in)
   !> @param Ndim: data set dimensionality (not used if nogeo=1)
   !> @param Locations: coordinates used for clustering (not used if nogeo=1)
   !> @param nns: nearest neighbours provided by user (referenced if nogeo=3 or 4)
   !> @param nlevel: If nevel>0: the number of top levels that have been ordered. If nlevel=-1, nlevel will be returned as the actual number of tree levels. (inout)
   !> @param tree: If nlevel>0: the order tree provided by the caller, if incomplete, the init routine will make it complete; if nlevel=-1, tree returns the list of actual leaf sizes (note that the length of tree needs to be at least 2**nlevel when passed into this function); if nlevel=0, not referenced  (inout)
   !> @param Permutation: return the permutation vector new2old (indexed from 1) (out)
   !> @param N_loc: number of local row/column indices (out)
   !> @param bmat_Cptr: the structure containing BPACK (out)
   !> @param option_Cptr: the structure containing option (in)
   !> @param stats_Cptr: the structure containing statistics (inout)
   !> @param msh_Cptr: the structure containing points and ordering information (out)
   !> @param ker_Cptr: the structure containing kernel quantities (out)
   !> @param ptree_Cptr: the structure containing process tree (in)
   !> @param C_FuncDistmn: the C_pointer to user-provided function to compute distance between any row and column of the matrix
   !> @param C_FuncNearFar: the C_pointer to user-provided function to determine whether a block (in permuted order) is compressible or not
   !> @param C_QuantApp: the C_pointer to user-defined quantities required to for entry evaluation,sampling,distance and compressibility test (in)
   subroutine C_BPACK_Construct_Init(N, Ndim, Locations, nns, nlevel, tree, Permutation, N_loc, bmat_Cptr, option_Cptr, stats_Cptr, msh_Cptr, ker_Cptr, ptree_Cptr, C_FuncDistmn, C_FuncNearFar, C_QuantApp) bind(c, name="c_bpack_construct_init_fortran")
      implicit none
      integer N, Ndim
      real(kind=8) Locations(*)
      integer nns(*)
      real(kind=8) para
      real(kind=8) tolerance, h, lam
      integer Primary_block, nn, mm, MyID_old, Maxlevel, give, need
      integer i, j, k, ii, edge, threads_num, nth, Dimn, nmpi, ninc, acam
      real(kind=8), parameter :: BPACK_cd = 299792458d0
      integer, allocatable:: groupmembers(:)
      integer nlevel, level
      integer Permutation(N), tree(*)
      integer N_loc
      ! type(matricesblock), pointer :: blocks_i
      integer groupm
      type(c_ptr) :: bmat_Cptr
      type(c_ptr) :: option_Cptr
      type(c_ptr) :: stats_Cptr
      type(c_ptr) :: msh_Cptr
      type(c_ptr) :: ker_Cptr
      type(c_ptr) :: ptree_Cptr
      type(c_ptr), intent(in), target :: C_QuantApp
      type(c_funptr), intent(in), value, target :: C_FuncDistmn
      type(c_funptr), intent(in), value, target :: C_FuncNearFar

      type(Hoption), pointer::option
      type(Hstat), pointer::stats
      type(mesh), pointer::msh
      type(kernelquant), pointer::ker
      type(Bmatrix), pointer::bmat
      type(proctree), pointer::ptree
      integer seed_myid(50)
      integer times(8)
      real(kind=8) t1, t2, x, y, z, r, theta, phi
      real(kind=8):: Memory = 0d0, error
      character(len=1024)  :: strings
      integer(kind=8) idx,kk,knn
      integer group

      call c_f_pointer(option_Cptr, option)
      call c_f_pointer(stats_Cptr, stats)
      call c_f_pointer(ptree_Cptr, ptree)

      call assert(option%xyzsort /= TM_GRAM, 'gram distance based clustering is not supported in this interface')

      !>**** allocate BPACK solver structures
      allocate (bmat)
      ! allocate(option)
      ! allocate(stats)
      allocate (msh)
      allocate (ker)

      stats%Flop_Fill = 0
      stats%Time_Fill = 0
      stats%Time_Entry = 0
      stats%Time_Entry_Traverse = 0
      stats%Time_Entry_BF = 0
      stats%Time_Entry_Comm = 0
#ifdef HAVE_MPI
      if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) 'NUMBER_MPI=', ptree%nproc
#endif
      threads_num = 1
      CALL getenv("OMP_NUM_THREADS", strings)
      strings = TRIM(strings)
      if (LEN_TRIM(strings) > 0) then
         read (strings, *) threads_num
      endif
      if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) 'OMP_NUM_THREADS=', threads_num
#ifdef HAVE_OPENMP
      call OMP_set_num_threads(threads_num)
#endif

      !>**** create a random seed
      ! call DATE_AND_TIME(values=times)     ! Get the current time
      ! seed_myid(1) = times(4)*(360000*times(5) + 6000*times(6) + 100*times(7) + times(8))
      ! seed_myid(1) = myid*1000
      ! call RANDOM_SEED(PUT=seed_myid)
      call init_random_seed()

      if (ptree%MyID == Main_ID .and. option%verbosity >= 0) then
         write (*, *) "BPACK_BUTTERFLY_SOLVER"
         write (*, *) "   "
      endif

      !>**** register the user-defined function and type in ker
      if (option%nogeo == 2) then
         ker%C_QuantApp => C_QuantApp
         ker%C_FuncDistmn => C_FuncDistmn
         ker%C_FuncNearFar => C_FuncNearFar
      endif

      msh%Nunk = N

      t1 = MPI_Wtime()

      if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) "User-supplied kernel:"

      if(nlevel>0)then
         Maxlevel = nlevel
         allocate (msh%pretree(2**Maxlevel))

         msh%pretree(1:2**Maxlevel) = tree(1:2**Maxlevel)

         !>**** make 0-element node a 1-element node

         ! write(*,*)'before adjustment:',msh%pretree
         call assert(N>=2**Maxlevel,'The incomplete tree cannot be made complete. Try decreasing tree levels')
         need = 0
         do ii = 1, 2**Maxlevel
            if (msh%pretree(ii) == 0) need = need + 1
         enddo
         do while (need > 0)
            give = ceiling_safe(need/dble(2**Maxlevel - need))
            do ii = 1, 2**Maxlevel
               nn = msh%pretree(ii)
               if (nn > 1) then
                  msh%pretree(ii) = msh%pretree(ii) - min(min(nn - 1, give), need)
                  need = need - min(min(nn - 1, give), need)
               endif
            enddo
         enddo
         do ii = 1, 2**Maxlevel
            if (msh%pretree(ii) == 0) msh%pretree(ii) = 1
         enddo
         ! write(*,*)'after adjustment:',msh%pretree
         tree(1:2**Maxlevel) = msh%pretree(1:2**Maxlevel)
      else
         Maxlevel = 0
         allocate (msh%pretree(2**Maxlevel))
         msh%pretree(1:2**Maxlevel) = N
      endif
      call LogMemory(stats, SIZEOF(msh%pretree)/1024.0d3)


      !>**** the geometry points are provided by user
      if (option%nogeo == 0 .or. option%nogeo == 4) then
         if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) "User-supplied kernel requiring reorder:"
         Dimn = Ndim
         allocate (msh%xyz(Dimn, 1:msh%Nunk))
         call LogMemory(stats, SIZEOF(msh%xyz)/1024.0d3)
         call LogMemory(stats, msh%Nunk*Dimn*8d0/1024.0d3) ! this assumes that the user will deallocate Locations at a much later time
         ii = 0
         do edge = 1, msh%Nunk
            msh%xyz(1:Dimn, edge) = Locations(ii + 1:ii + Dimn)
            ii = ii + Dimn
         enddo
      endif

      if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) "    "
      t2 = MPI_Wtime()

      t1 = MPI_Wtime()
      if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) "Hierarchical format......"
      call Cluster_partition(bmat, option, msh, ker, stats, ptree)
      call BPACK_structuring(bmat, option, msh, ker, ptree, stats)
      if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) "Hierarchical format finished"
      if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) "    "
      t2 = MPI_Wtime()

      if ((option%nogeo == 3 .or. option%nogeo == 4) .and. option%knn > 0) then
         allocate (msh%nns(msh%Nunk, option%knn))
         call LogMemory(stats, SIZEOF(msh%nns)/1024.0d3)
         do ii = 1, msh%Nunk
         do kk = 1, option%knn
            knn = option%knn
            idx=kk + (msh%new2old(ii) - 1)*knn
            if (nns(idx) /= 0) then
               msh%nns(ii, kk) = msh%old2new(nns(idx))
            else
               msh%nns(ii, kk) = 0
            endif
         enddo
         enddo
      endif

      !>**** return the permutation vector
      N_loc = msh%idxe - msh%idxs + 1
      ! if (ptree%MyID == Main_ID) then
         do edge = 1, N
            Permutation(edge) = msh%new2old(edge)
         enddo
         call LogMemory(stats, SIZEOF(Permutation)/1024.0d3) ! this assumes that the user will deallocate Permutation at a much later time
      ! endif


      !>**** return the clustering tree
      if(nlevel==-1)then
         do group = 2**bmat%Maxlevel, 2**(bmat%Maxlevel + 1) - 1
            tree(group-2**bmat%Maxlevel+1) = msh%basis_group(group)%tail - msh%basis_group(group)%head + 1
         enddo
         nlevel = bmat%Maxlevel
         call LogMemory(stats, 2**bmat%Maxlevel*8/1024.0d3) ! this assumes that the user will deallocate tree at a much later time
      endif

      !>**** return the C address of BPACK structures to C caller
      bmat_Cptr = c_loc(bmat)
      option_Cptr = c_loc(option)
      stats_Cptr = c_loc(stats)
      msh_Cptr = c_loc(msh)
      ker_Cptr = c_loc(ker)
      ptree_Cptr = c_loc(ptree)

   end subroutine C_BPACK_Construct_Init


!>**** C interface of the tree plan of a distributed64 matrix of format 1, 2, 3 or 5: the depth of its cluster
   !> tree and every process's range of the tree order, neither of which depends on the points
   !> @param N: matrix size, < 2^31 (in)
   !> @param Maxlevel: the depth, as Cluster_partition computes it (out)
   !> @param ranges: process p's first and last tree index in ranges(2*p+1), ranges(2*p+2); first > last
   !>        for a process without indices (out, 2*nproc)
   !> @param option_Cptr, ptree_Cptr: the options and the process tree of the matrix (in)
   subroutine C_BPACK_Tree_Plan(N, Maxlevel, ranges, option_Cptr, ptree_Cptr) bind(c, name="c_bpack_tree_plan_fortran")
      implicit none
      integer N, Maxlevel
      integer ranges(*)
      type(c_ptr) :: option_Cptr
      type(c_ptr) :: ptree_Cptr
      type(Hoption), pointer::option
      type(proctree), pointer::ptree

      call c_f_pointer(option_Cptr, option)
      call c_f_pointer(ptree_Cptr, ptree)
      Maxlevel = BPACK_Tree_Maxlevel(N, 0, option, ptree)
      call BPACK_Tree_Ranges(N, Maxlevel, option, ptree, ranges(1:2*ptree%nproc))
   end subroutine C_BPACK_Tree_Plan


!>**** C interface of the initialization of a distributed64 matrix of format 1, 2, 3 or 5 from its cluster
   !> tree (c_bpack_construct_init_distributed64 clusters the points without gathering them): the groups'
   !> ranges are the halvings of 1..N (BPACK_Tree_Group_Ranges), their geometry is given.  No coordinates,
   !> new2old or old2new are kept; the entry callbacks take tree indices (msh%distributed64).
   !> @param N: matrix size (in)
   !> @param Ndim: the points' dimension; 0 without geometry (nogeo 1) (in)
   !> @param Maxlevel: the tree's depth, from c_bpack_tree_plan_fortran (in)
   !> @param centers: Ndim x (2^(Maxlevel+1)-1), every group's center (in; unused when Ndim is 0)
   !> @param radii: every group's radius (in)
   !> @param boundaries: 2 x (2^(Maxlevel+1)-1), every group's CKD split: the dimension and the coordinate (in)
   !> @param N_loc: the number of local row/column indices (out)
   !> @param bmat_Cptr, option_Cptr, stats_Cptr, msh_Cptr, ker_Cptr, ptree_Cptr: as c_bpack_construct_init's
   subroutine C_BPACK_Construct_Init_Tree(N, Ndim, Maxlevel, centers, radii, boundaries, N_loc, bmat_Cptr, option_Cptr, stats_Cptr, msh_Cptr, ker_Cptr, ptree_Cptr) bind(c, name="c_bpack_construct_init_tree_fortran")
      implicit none
      integer N, Ndim, Maxlevel, N_loc
      real(kind=8) centers(*), radii(*), boundaries(*)
      type(c_ptr) :: bmat_Cptr
      type(c_ptr) :: option_Cptr
      type(c_ptr) :: stats_Cptr
      type(c_ptr) :: msh_Cptr
      type(c_ptr) :: ker_Cptr
      type(c_ptr) :: ptree_Cptr
      type(Hoption), pointer::option
      type(Hstat), pointer::stats
      type(mesh), pointer::msh
      type(kernelquant), pointer::ker
      type(Bmatrix), pointer::bmat
      type(proctree), pointer::ptree
      integer threads_num, group, Maxgroup
      integer, allocatable :: heads(:), tails(:)
      character(len=1024)  :: strings

      call c_f_pointer(option_Cptr, option)
      call c_f_pointer(stats_Cptr, stats)
      call c_f_pointer(ptree_Cptr, ptree)

      allocate (bmat)
      allocate (msh)
      allocate (ker)
      stats%Flop_Fill = 0
      stats%Time_Fill = 0
      stats%Time_Entry = 0
      stats%Time_Entry_Traverse = 0
      stats%Time_Entry_BF = 0
      stats%Time_Entry_Comm = 0
#ifdef HAVE_MPI
      if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) 'NUMBER_MPI=', ptree%nproc
#endif
      threads_num = 1
      CALL getenv("OMP_NUM_THREADS", strings)
      strings = TRIM(strings)
      if (LEN_TRIM(strings) > 0) then
         read (strings, *) threads_num
      endif
      if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) 'OMP_NUM_THREADS=', threads_num
#ifdef HAVE_OPENMP
      call OMP_set_num_threads(threads_num)
#endif
      call init_random_seed()
      if (ptree%MyID == Main_ID .and. option%verbosity >= 0) then
         write (*, *) "BPACK_BUTTERFLY_SOLVER"
         write (*, *) "   "
         write (*, *) "User-supplied kernel, points clustered across the processes (distributed64):"
         write (*, *) "    "
         write (*, *) "Hierarchical format......"
      endif

      msh%Nunk = N
      msh%distributed64 = .true.
      msh%Nunk64 = N
      call BPACK_Allocate_Format(bmat, option, Maxlevel)
      Maxgroup = 2**(Maxlevel + 1) - 1
      msh%Maxgroup = Maxgroup
      allocate (msh%basis_group(Maxgroup))
      call LogMemory(stats, SIZEOF(msh%basis_group)/1024.0d3)
      if (ptree%MyID == Main_ID .and. option%verbosity >= 0) then
         write (*, *) ''
         write (*, *) 'Maxlevel_for_blocks:', Maxlevel
         write (*, *) 'N_leaf:', int(msh%Nunk/(2**Maxlevel))
         write (*, *) ''
      endif
      allocate (heads(Maxgroup), tails(Maxgroup))
      call BPACK_Tree_Group_Ranges(N, Maxlevel, heads, tails)
      do group = 1, Maxgroup
         msh%basis_group(group)%head = heads(group)
         msh%basis_group(group)%tail = tails(group)
         if (Ndim > 0) then
            allocate (msh%basis_group(group)%center(Ndim))
            msh%basis_group(group)%center = centers((group - 1)*Ndim + 1:group*Ndim)
            msh%basis_group(group)%radius = radii(group)
         endif
         msh%basis_group(group)%boundary(1:2) = boundaries(2*group - 1:2*group)
      enddo
      deallocate (heads, tails)

      call BPACK_structuring(bmat, option, msh, ker, ptree, stats)
      if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) "Hierarchical format finished"
      if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) "    "

      N_loc = max(0, msh%idxe - msh%idxs + 1)
      msh%Ninternal_loc64 = N_loc
      msh%idxs64 = msh%idxs
      msh%idxe64 = msh%idxs + N_loc - 1

      bmat_Cptr = c_loc(bmat)
      option_Cptr = c_loc(option)
      stats_Cptr = c_loc(stats)
      msh_Cptr = c_loc(msh)
      ker_Cptr = c_loc(ker)
      ptree_Cptr = c_loc(ptree)
   end subroutine C_BPACK_Construct_Init_Tree



   subroutine C_BPACK_Wrap_H2(bmat_Cptr, h2_ptr) bind(c, name="c_bpack_wrap_h2")
      use iso_c_binding
      implicit none
      type(c_ptr)         :: bmat_Cptr
      type(c_ptr), value  :: h2_ptr
      type(Bmatrix), pointer :: bmat
      allocate(bmat)
      bmat%h2   = h2_ptr
      bmat_Cptr = c_loc(bmat)
   end subroutine C_BPACK_Wrap_H2

   subroutine C_BPACK_Get_H2(bmat_Cptr, h2_ptr) bind(c, name="c_bpack_get_h2")
      use iso_c_binding
      implicit none
      type(c_ptr), value :: bmat_Cptr
      type(c_ptr)        :: h2_ptr
      type(Bmatrix), pointer :: bmat
      call c_f_pointer(bmat_Cptr, bmat)
      h2_ptr = bmat%h2
   end subroutine C_BPACK_Get_H2

!>**** C interface of reading the GPU state of a non-H2 matrix (null if none)
   subroutine C_BPACK_Get_Gpu(bmat_Cptr, gpu_ptr) bind(c, name="c_bpack_get_gpu")
      use iso_c_binding
      implicit none
      type(c_ptr), value :: bmat_Cptr
      type(c_ptr)        :: gpu_ptr
      type(Bmatrix), pointer :: bmat
      call c_f_pointer(bmat_Cptr, bmat)
      gpu_ptr = bmat%gpu
   end subroutine C_BPACK_Get_Gpu

!>**** C interface of attaching a GPU state to a non-H2 matrix (which then owns it)
   subroutine C_BPACK_Set_Gpu(bmat_Cptr, gpu_ptr) bind(c, name="c_bpack_set_gpu")
      use iso_c_binding
      implicit none
      type(c_ptr), value :: bmat_Cptr
      type(c_ptr), value :: gpu_ptr
      type(Bmatrix), pointer :: bmat
      call c_f_pointer(bmat_Cptr, bmat)
      call assert(.not. c_associated(bmat%gpu), 'c_bpack_set_gpu: the matrix already has a GPU state')
      bmat%gpu = gpu_ptr
      if (associated(bmat%ho_bf)) bmat%ho_bf%gpu = gpu_ptr
   end subroutine C_BPACK_Set_Gpu

!>**** C interface of reading the distributed64 state of a format 1, 2, 3 or 5 matrix (null if the matrix was made with c_bpack_construct_init)
   subroutine C_BPACK_Get_Dist64(bmat_Cptr, dist64_ptr) bind(c, name="c_bpack_get_dist64")
      use iso_c_binding
      implicit none
      type(c_ptr), value :: bmat_Cptr
      type(c_ptr)        :: dist64_ptr
      type(Bmatrix), pointer :: bmat
      call c_f_pointer(bmat_Cptr, bmat)
      dist64_ptr = bmat%dist64
   end subroutine C_BPACK_Get_Dist64

!>**** C interface of attaching the distributed64 state to a format 1, 2, 3 or 5 matrix (which then owns it, c_bpack_delete)
   subroutine C_BPACK_Set_Dist64(bmat_Cptr, dist64_ptr) bind(c, name="c_bpack_set_dist64")
      use iso_c_binding
      implicit none
      type(c_ptr), value :: bmat_Cptr
      type(c_ptr), value :: dist64_ptr
      type(Bmatrix), pointer :: bmat
      call c_f_pointer(bmat_Cptr, bmat)
      call assert(.not. c_associated(bmat%dist64), 'c_bpack_set_dist64: the matrix already has a distributed64 state')
      bmat%dist64 = dist64_ptr
   end subroutine C_BPACK_Set_Dist64

!>**** C interface of the last step of the initialization of a distributed64 matrix of format 1, 2, 3 or 5,
   !> after c_bpack_set_dist64 (collective): its mesh gets the state (msh%dist64), and with knn > 0 the
   !> points' nearest neighbours are found across the ranks (FindKNNs_distributed64)
   !> @param bmat_Cptr, option_Cptr, stats_Cptr, msh_Cptr, ker_Cptr, ptree_Cptr: as c_bpack_construct_init's
   subroutine C_BPACK_Dist64_Attach(bmat_Cptr, option_Cptr, stats_Cptr, msh_Cptr, ker_Cptr, ptree_Cptr) bind(c, name="c_bpack_dist64_attach_fortran")
      implicit none
      type(c_ptr) :: bmat_Cptr
      type(c_ptr) :: option_Cptr
      type(c_ptr) :: stats_Cptr
      type(c_ptr) :: msh_Cptr
      type(c_ptr) :: ker_Cptr
      type(c_ptr) :: ptree_Cptr
      type(Hoption), pointer::option
      type(Hstat), pointer::stats
      type(mesh), pointer::msh
      type(kernelquant), pointer::ker
      type(Bmatrix), pointer::bmat
      type(proctree), pointer::ptree

      call c_f_pointer(bmat_Cptr, bmat)
      call c_f_pointer(option_Cptr, option)
      call c_f_pointer(stats_Cptr, stats)
      call c_f_pointer(msh_Cptr, msh)
      call c_f_pointer(ker_Cptr, ker)
      call c_f_pointer(ptree_Cptr, ptree)
      call BPACK_require(msh%distributed64 .and. c_associated(bmat%dist64), &
                         'c_bpack_dist64_attach_fortran: not a distributed64 matrix')
      msh%dist64 = bmat%dist64
      if (option%knn > 0) call FindKNNs_distributed64(option, msh, ker, stats, ptree)
   end subroutine C_BPACK_Dist64_Attach


   subroutine C_BPACK_Set_Mesh_H2(N, new2old, idxs, idxe, nproc, rank_idxs, rank_idxe, nmin_leaf, msh_Cptr) bind(c, name="c_bpack_set_mesh_h2")
      implicit none
      integer N, nproc, nmin_leaf
      integer new2old(N)
      integer idxs, idxe
      integer rank_idxs(nproc), rank_idxe(nproc)
      type(c_ptr) :: msh_Cptr
      type(mesh), pointer::msh
      integer ii, level, Lrank, Maxlevel, extra, minsize, group, head, tail, mid
      integer rh, rt, rmid, minleaf, ngrp
      integer, allocatable :: rhd(:), rtl(:), th(:), tt(:)
      character(len=256) :: msg

      allocate(msh)
      msh%Nunk = N
      allocate (msh%new2old(N))
      allocate (msh%old2new(N))
      msh%new2old = new2old
      do ii = 1, N
         msh%old2new(msh%new2old(ii)) = ii
      enddo
      msh%idxs = idxs
      msh%idxe = idxe

      !>**** The index tree a butterfly block built on this mesh needs:
      !> C_BF_Construct_Init reads Maxgroup and basis_group, and
      !> ComputeParallelIndices derives the block's M_p/N_p from the groups at
      !> the level of the process tree, so those levels have to carry the
      !> ranks' own ranges for the block to come out distributed exactly as
      !> this H2 is.  Without this the mesh reached C_BF_Construct_Init with
      !> Maxgroup undefined.  The process tree splits a group's ranks the way
      !> NumberingPtree does: ranks [rh,rt] bisect at (rh+rt)/2, and a group
      !> left with a single rank hands that rank to both children.  Mirroring
      !> that here makes basis_group agree with pgrp at every level for any
      !> rank count, not only a power of two; a one-rank group still splits its
      !> index range, or the index tree would not partition 1..N.  The levels
      !> below the process tree split evenly and only give the depth other
      !> code asserts on.
      Lrank = 0
      do while (2**Lrank < nproc)
         Lrank = Lrank + 1
      enddo
      minsize = N
      do ii = 1, nproc
         minsize = min(minsize, rank_idxe(ii) - rank_idxs(ii) + 1)
      enddo
      call BPACK_require(minsize >= 1, &
         'c_bpack_set_mesh_h2: a rank holds no points; it cannot carry a share of a butterfly block')
      call BPACK_require(rank_idxs(1) == 1 .and. rank_idxe(nproc) == N, &
         'c_bpack_set_mesh_h2: the ranks index ranges do not tile 1..N')

      ngrp = 2**(Lrank + 1) - 1
      allocate (rhd(ngrp), rtl(ngrp), th(ngrp), tt(ngrp))
      rhd(1) = 0; rtl(1) = nproc - 1
      th(1) = 1; tt(1) = N
      do level = 0, Lrank - 1
         do group = 2**level, 2**(level + 1) - 1
            rh = rhd(group); rt = rtl(group)
            head = th(group); tail = tt(group)
            if (rh == rt) then
               rhd(2*group) = rh; rtl(2*group) = rt
               rhd(2*group + 1) = rh; rtl(2*group + 1) = rt
               mid = head + (tail - head + 1)/2 - 1
            else
               rmid = (rh + rt)/2
               rhd(2*group) = rh; rtl(2*group) = rmid
               rhd(2*group + 1) = rmid + 1; rtl(2*group + 1) = rt
               mid = rank_idxe(rmid + 1)
            endif
            th(2*group) = head; tt(2*group) = mid
            th(2*group + 1) = mid + 1; tt(2*group + 1) = tail
         enddo
      enddo

      minleaf = N
      rmid = 0
      do group = 2**Lrank, 2**(Lrank + 1) - 1
         if (tt(group) - th(group) + 1 < minleaf) then
            minleaf = tt(group) - th(group) + 1
            rmid = rhd(group)
         endif
      enddo
      !>**** A rank alone in a group above the process tree's leaves halves its
      !> range at each level left, so it needs 2^(levels left) points (two for
      !> a rank alone one level up, with a rank count not a power of two); the
      !> H2 tree depth is chosen for that (butterfly::mesh_points_needed)
      if (minleaf < 1) then
         write (msg, '(A,I0,A,I0,A,I0,A)') 'c_bpack_set_mesh_h2: rank ', rmid, ' of ', nproc, ' holds ', &
            rank_idxe(rmid + 1) - rank_idxs(rmid + 1) + 1, &
            ' point(s), too few to split its range down to the process tree leaves (an empty index group)'
         call BPACK_require(.false., trim(msg))
      endif
      !>**** How far below the process tree the index tree goes.  It used to
      !> stop at 2 extra levels, which only gave the depth other code asserts
      !> on; but a butterfly block built on this mesh takes its depth from
      !> here (level_butterfly = Maxlevel - 1 in C_BF_Construct_Init), so that
      !> cap pinned F12/F21/S at about log2(nproc)+3 levels however large the
      !> matrix was, leaving few blocks per level to spread over the threads
      !> and a high rank in each.  Go down to nmin_leaf points a group
      !> instead, which is what the caller's leaf size asks for, and keep a
      !> hard stop so a tiny nmin_leaf cannot run the tree away.
      extra = 0
      do while (extra < 16 .and. minleaf/(2**(extra + 1)) >= max(nmin_leaf, 1))
         extra = extra + 1
      enddo
      Maxlevel = Lrank + extra
      msh%Maxgroup = 2**(Maxlevel + 1) - 1
      allocate (msh%basis_group(msh%Maxgroup))
      do group = 1, ngrp
         msh%basis_group(group)%head = th(group)
         msh%basis_group(group)%tail = tt(group)
      enddo
      deallocate (rhd, rtl, th, tt)
      do level = Lrank, Maxlevel - 1
         do group = 2**level, 2**(level + 1) - 1
            head = msh%basis_group(group)%head
            tail = msh%basis_group(group)%tail
            mid = head + (tail - head + 1)/2 - 1
            msh%basis_group(2*group)%head = head
            msh%basis_group(2*group)%tail = mid
            msh%basis_group(2*group + 1)%head = mid + 1
            msh%basis_group(2*group + 1)%tail = tail
         enddo
      enddo

      msh_Cptr = c_loc(msh)
   end subroutine C_BPACK_Set_Mesh_H2

   subroutine C_BPACK_Set_Mesh_Distributed64(N_global, N_input_local, N_internal_local, internal_global_start, msh_Cptr) bind(c, name="c_bpack_set_mesh_distributed64")
      use iso_c_binding
      implicit none
      integer(c_int64_t), intent(in) :: N_global
      integer(c_int64_t), intent(in) :: N_input_local
      integer(c_int64_t), intent(in) :: N_internal_local
      integer(c_int64_t), intent(in) :: internal_global_start
      type(c_ptr) :: msh_Cptr
      type(mesh), pointer :: msh

      allocate(msh)
      msh%Nunk = 0
      msh%idxs = 1
      msh%idxe = 0
      msh%distributed64 = .true.
      msh%Nunk64 = N_global
      msh%Ninput_loc64 = N_input_local
      msh%Ninternal_loc64 = N_internal_local
      msh%idxs64 = internal_global_start
      msh%idxe64 = internal_global_start + N_internal_local - 1
      msh_Cptr = c_loc(msh)
   end subroutine C_BPACK_Set_Mesh_Distributed64


!>**** C interface of multi-dimensional BF construction via entry evaluation
   !> @param Ns: size for each dimension (in)
   !> @param Nmax: maximum size among all dimensions (in)
   !> @param Ndim: data set dimensionality (in)
   !> @param Locations: coordinates (1D coordinates per dimension) used for clustering (in)
   !> @param Permutation: return the permutation vector (per dimension) new2old (indexed from 1) (out)
   !> @param N_loc: number of local row/column indices (per dimension) (out)
   !> @param bmat_Cptr: the structure containing the compressed operator (out)
   !> @param option_Cptr: the structure containing option (in)
   !> @param stats_Cptr: the structure containing statistics (inout)
   !> @param msh_Cptr: the structure containing points and ordering information per dimension (out)
   !> @param ker_Cptr: the structure containing kernel quantities (out)
   !> @param ptree_Cptr: the structure containing process tree (in)
   !> @param C_FuncNearFar_MD: the C_pointer to user-provided function to determine whether a block (in permuted order) is compressible or not
   !> @param C_QuantApp: the C_pointer to user-defined quantities required to for entry evaluation,sampling,distance and compressibility test (in)
   subroutine C_BPACK_MD_Construct_Init(Ns, Nmax, Ndim, Locations, Permutation, N_loc, bmat_Cptr, option_Cptr, stats_Cptr, msh_Cptr, ker_Cptr, ptree_Cptr, C_FuncNearFar_MD, C_QuantApp) bind(c, name="c_bpack_md_construct_init")
      implicit none
      integer Ndim,Nmax
      integer Ns(Ndim)
      real(kind=8) Locations(*)
      real(kind=8) para
      real(kind=8) tolerance, h, lam
      integer Primary_block, nn, mm, MyID_old, Maxlevel, give, need
      integer i, j, k, ii, edge, threads_num, nth, nmpi, ninc, acam
      real(kind=8), parameter :: BPACK_cd = 299792458d0
      integer, allocatable:: groupmembers(:)
      integer nlevel, level, dim_i
      integer Permutation(Nmax*Ndim)
      integer N_loc(Ndim)
      ! type(matricesblock), pointer :: blocks_i
      integer groupm
      type(c_ptr) :: bmat_Cptr
      type(c_ptr) :: option_Cptr
      type(c_ptr) :: stats_Cptr
      type(c_ptr) :: msh_Cptr
      type(c_ptr) :: ker_Cptr
      type(c_ptr) :: ptree_Cptr
      type(c_ptr), intent(in), target :: C_QuantApp
      type(c_funptr), intent(in), value, target :: C_FuncNearFar_MD

      type(Hoption), pointer::option
      type(Hstat), pointer::stats
      type(mesh), pointer::msh(:)
      type(kernelquant), pointer::ker
      type(Bmatrix), pointer::bmat
      type(proctree), pointer::ptree
      integer seed_myid(50)
      integer times(8)
      real(kind=8) t1, t2, structure_time, structure_time_max, x, y, z, r, theta, phi
      real(kind=8):: Memory = 0d0, error
      character(len=1024)  :: strings
      integer(kind=8) idx,kk,knn

      call c_f_pointer(option_Cptr, option)
      call c_f_pointer(stats_Cptr, stats)
      call c_f_pointer(ptree_Cptr, ptree)

      call assert(option%xyzsort /= TM_GRAM, 'gram distance based clustering is not supported in this interface')

      !>**** allocate BPACK solver structures
      allocate (bmat)
      ! allocate(option)
      ! allocate(stats)
      allocate (msh(Ndim))
      allocate (ker)

      stats%Flop_Fill = 0
      stats%Time_Fill = 0
      stats%Time_Entry = 0
      stats%Time_Entry_Traverse = 0
      stats%Time_Entry_BF = 0
      stats%Time_Entry_Comm = 0

      if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) 'NUMBER_MPI=', ptree%nproc

      threads_num = 1
      CALL getenv("OMP_NUM_THREADS", strings)
      strings = TRIM(strings)
      if (LEN_TRIM(strings) > 0) then
         read (strings, *) threads_num
      endif
      if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) 'OMP_NUM_THREADS=', threads_num
#ifdef HAVE_OPENMP
      call OMP_set_num_threads(threads_num)
#endif

      !>**** create a random seed
      ! call DATE_AND_TIME(values=times)     ! Get the current time
      ! seed_myid(1) = times(4)*(360000*times(5) + 6000*times(6) + 100*times(7) + times(8))
      ! seed_myid(1) = myid*1000
      ! call RANDOM_SEED(PUT=seed_myid)
      call init_random_seed()

      if (ptree%MyID == Main_ID .and. option%verbosity >= 0) then
         write (*, *) "BPACK_BUTTERFLY_SOLVER"
         write (*, *) "   "
      endif

      !>**** register the user-defined function and type in ker
      if (option%nogeo == 2) then
         ker%C_QuantApp => C_QuantApp
         ker%C_FuncNearFar_MD => C_FuncNearFar_MD
      endif

      t1 = MPI_Wtime()

      if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) "User-supplied kernel:"
      Maxlevel = nlevel



      !>**** the geometry points are provided by user
      if (option%nogeo == 0 .or. option%nogeo == 4) then
         if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) "User-supplied kernel requiring reorder:"
         do dim_i=1,Ndim
            msh(dim_i)%Nunk = Ns(dim_i)
            allocate (msh(dim_i)%xyz(1, 1:msh(dim_i)%Nunk))
            ii = dim_i-1
            do edge = 1, msh(dim_i)%Nunk
               msh(dim_i)%xyz(1, edge) = Locations(ii + 1)
               ii = ii + Ndim
            enddo
         enddo
      endif

      if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) "    "
      t2 = MPI_Wtime()

      t1 = MPI_Wtime()
      if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) "Hierarchical format......"
      call Cluster_partition_MD(Ndim, bmat, option, msh, ker, stats, ptree)
      call BPACK_structuring_MD(Ndim, bmat, option, msh, ker, ptree, stats)
      t2 = MPI_Wtime()
      structure_time = t2 - t1
      call MPI_Allreduce(structure_time, structure_time_max, 1, MPI_DOUBLE_PRECISION, MPI_MAX, ptree%Comm, i)
      if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) "Hierarchical format finished"
      if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) &
         "Hierarchical format time:", structure_time_max, "Seconds"
      if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) "    "

      !>**** return the permutation vector
      Permutation=-1
      do dim_i=1,Ndim
         N_loc(dim_i) = msh(dim_i)%idxe - msh(dim_i)%idxs + 1
         ! if (ptree%MyID == Main_ID) then
            do edge = 1, Ns(dim_i)
               Permutation(edge+(dim_i-1)*Nmax) = msh(dim_i)%new2old(edge)
            enddo
         ! endif
      enddo

      !>**** return the C address of BPACK structures to C caller
      bmat_Cptr = c_loc(bmat)
      option_Cptr = c_loc(option)
      stats_Cptr = c_loc(stats)
      msh_Cptr = c_loc(msh)
      ker_Cptr = c_loc(ker)
      ptree_Cptr = c_loc(ptree)

   end subroutine C_BPACK_MD_Construct_Init



!>**** C interface of converting from new,local index to old, global index, the indexs start from 1
   !> @param newidx_loc: new, local index, from 1 to Nloc
   !> @param oldidx: old, global index, from 1 to N (out)
   !> @param msh_Cptr: the structure containing points and ordering information
   subroutine C_BPACK_New2Old(msh_Cptr, newidx_loc, oldidx) bind(c, name="c_bpack_new2old")
      implicit none
      integer newidx_loc,oldidx
      type(c_ptr) :: msh_Cptr
      type(mesh), pointer::msh

      call c_f_pointer(msh_Cptr, msh)
      call BPACK_require(allocated(msh%new2old), 'c_bpack_new2old: a distributed64 matrix keeps no new2old '// &
                         '(c_bpack_get_distributed_layout64 holds its ordering)')
      oldidx = msh%new2old(msh%idxs + newidx_loc - 1)

   end subroutine C_BPACK_New2Old



!>**** C interface of converting from old, global index to new, global index, the indexs start from 1
   !> @param newidx: new, global index, from 1 to N (out)
   !> @param oldidx: old, global index, from 1 to N (in)
   !> @param msh_Cptr: the structure containing points and ordering information
   subroutine C_BPACK_Old2New(msh_Cptr, oldidx, newidx) bind(c, name="c_bpack_old2new")
      implicit none
      integer newidx,oldidx
      type(c_ptr) :: msh_Cptr
      type(mesh), pointer::msh

      call c_f_pointer(msh_Cptr, msh)
      call BPACK_require(allocated(msh%old2new), 'c_bpack_old2new: a distributed64 matrix keeps no old2new '// &
                         '(c_bpack_get_distributed_layout64 holds its ordering)')
      newidx = msh%old2new(oldidx)

   end subroutine C_BPACK_Old2New



!>**** C interface of getting the start index and local (and global) number of indices (in the permuted order)
   !> @param msh_Cptr: the structure containing points and ordering information
   subroutine C_BPACK_LocalIndices(msh_Cptr, idxs, Nlocal, Nglobal) bind(c, name="c_bpack_localindices")
      implicit none
      integer idxs, Nlocal, Nglobal
      type(c_ptr) :: msh_Cptr
      type(mesh), pointer::msh

      call c_f_pointer(msh_Cptr, msh)
      idxs=msh%idxs
      Nlocal = msh%idxe - msh%idxs + 1
      Nglobal = msh%Nunk
   end subroutine C_BPACK_LocalIndices





!>**** C interface of converting from new,local index to old, global index, the indexs start from 1. Both newidx_loc and oldidx are Ndim dimensional.
   !> @param newidx_loc: new, local index, from 1 to Nloc
   !> @param oldidx: old, global index, from 1 to N (out)
   !> @param msh_Cptr: the structure containing points and ordering information
   subroutine C_BPACK_MD_New2Old(Ndim, msh_Cptr, newidx_loc, oldidx) bind(c, name="c_bpack_md_new2old")
      implicit none
      integer Ndim,dim_i
      integer newidx_loc(Ndim),oldidx(Ndim)
      type(c_ptr) :: msh_Cptr
      type(mesh), pointer::msh(:)

      call c_f_pointer(msh_Cptr, msh, [Ndim])
      do dim_i=1,Ndim
         oldidx(dim_i) = msh(dim_i)%new2old(msh(dim_i)%idxs + newidx_loc(dim_i) - 1)
      enddo

   end subroutine C_BPACK_MD_New2Old


!>**** C interface of converting from new,global index to old, global index. Both newidx_glo and oldidx are Ndim dimensional.
   subroutine C_BPACK_MD_Global_New2Old(Ndim, msh_Cptr, newidx_glo, oldidx) bind(c, name="c_bpack_md_global_new2old")
      implicit none
      integer Ndim,dim_i
      integer newidx_glo(Ndim),oldidx(Ndim)
      type(c_ptr) :: msh_Cptr
      type(mesh), pointer::msh(:)

      call c_f_pointer(msh_Cptr, msh, [Ndim])
      do dim_i=1,Ndim
         oldidx(dim_i) = msh(dim_i)%new2old(newidx_glo(dim_i))
      enddo

   end subroutine C_BPACK_MD_Global_New2Old




!>**** C interface of converting from old, global index to new, global index, the indexs start from 1
   !> @param newidx: new, global index, from 1 to N (out)
   !> @param oldidx: old, global index, from 1 to N (in)
   !> @param msh_Cptr: the structure containing points and ordering information
   subroutine C_BPACK_MD_Old2New(Ndim, msh_Cptr, oldidx, newidx) bind(c, name="c_bpack_md_old2new")
      implicit none
      integer Ndim,dim_i
      integer newidx(Ndim),oldidx(Ndim)
      type(c_ptr) :: msh_Cptr
      type(mesh), pointer::msh(:)

      call c_f_pointer(msh_Cptr, msh, [Ndim])
      do dim_i=1,Ndim
         newidx(dim_i) = msh(dim_i)%old2new(oldidx(dim_i))
      enddo
   end subroutine C_BPACK_MD_Old2New




!>**** C interface of getting the start index and local (and global) number of indices (in the permuted order)
   !> @param msh_Cptr: the structure containing points and ordering information
   subroutine C_BPACK_MD_LocalIndices(Ndim,msh_Cptr, idxs, Nlocal, Nglobal) bind(c, name="c_bpack_md_localindices")
      implicit none
      integer Ndim,dim_i
      integer idxs(Ndim),Nlocal(Ndim),Nglobal(Ndim)
      type(c_ptr) :: msh_Cptr
      type(mesh), pointer::msh(:)

      call c_f_pointer(msh_Cptr, msh, [Ndim])
      do dim_i=1,Ndim
         idxs(dim_i)=msh(dim_i)%idxs
         Nlocal(dim_i) = msh(dim_i)%idxe - msh(dim_i)%idxs + 1
         Nglobal(dim_i) = msh(dim_i)%Nunk
      enddo

   end subroutine C_BPACK_MD_LocalIndices




!>**** C interface of Fortran subroutine SingleIndexToMultiIndex for converting single index to multi-index
   !> @param Ndim: dimensionality
   !> @param dims(Ndim): size of each dimension
   !> @param single_index_in: single index
   !> @param multi_index(Ndim): multi_index
   !>**** convert single index to multi-index, assuming first index is the fastest
   subroutine C_SingleIndexToMultiIndex(Ndim,dims, single_index_in, multi_index)bind(c, name="c_bpack_singleindex_to_multiindex")
      implicit none
      integer:: Ndim
      integer:: dims(Ndim)
      integer :: single_index_in, multi_index(Ndim)
      call SingleIndexToMultiIndex(Ndim,dims, single_index_in, multi_index)
   end subroutine C_SingleIndexToMultiIndex


!>**** C interface of Fortran subroutine MultiIndexToSingleIndex for converting multi-index to single index
   !> @param Ndim: dimensionality
   !> @param dims(Ndim): size of each dimension
   !> @param single_index_in: single index
   !> @param multi_index(Ndim): multi_index
   !>**** convert single index to multi-index, assuming first index is the fastest
   subroutine C_MultiIndexToSingleIndex(Ndim,dims, single_index_in, multi_index)bind(c, name="c_bpack_multiindex_to_singleindex")
      implicit none
      integer:: Ndim
      integer:: dims(Ndim)
      integer :: single_index_in, multi_index(Ndim)
      call MultiIndexToSingleIndex(Ndim,dims, single_index_in, multi_index)
   end subroutine C_MultiIndexToSingleIndex



!>**** C interface of converting from new,local index to old, global index, the indexs start from 1
   !> @param newidx_loc: new, local index, from 1 to Nloc (in)
   !> @param oldidx: old, global index, from 1 to N (out)
   !> @param mshr_Cptr: the structure containing points and ordering information for the row dimension (in)
   subroutine C_BF_New2Old_Row(mshr_Cptr, newidx_loc, oldidx) bind(c, name="c_bf_new2old_row")
      implicit none
      integer newidx_loc,oldidx
      type(c_ptr) :: msh_Cptr
      type(c_ptr) :: mshr_Cptr
      type(mesh), pointer::msh,mshr

      call c_f_pointer(mshr_Cptr, mshr)
      oldidx = mshr%new2old(mshr%idxs + newidx_loc - 1)
   end subroutine C_BF_New2Old_Row

!>**** C interface of converting from new,local index to old, global index, the indexs start from 1
   !> @param newidx_loc: new, local index, from 1 to Nloc (in)
   !> @param oldidx: old, global index, from 1 to N (out)
   !> @param mshr_Cptr: the structure containing points and ordering information for the column dimension (in)
   subroutine C_BF_New2Old_Col(mshc_Cptr, newidx_loc, oldidx) bind(c, name="c_bf_new2old_col")
      implicit none
      integer newidx_loc,oldidx
      type(c_ptr) :: msh_Cptr
      type(c_ptr) :: mshc_Cptr
      type(mesh), pointer::msh,mshc

      call c_f_pointer(mshc_Cptr, mshc)
      oldidx = mshc%new2old(mshc%idxs + newidx_loc - 1)
   end subroutine C_BF_New2Old_Col

!>**** C interface of matrix construction via entry evaluation and using it for gram distance
   !> @param N: matrix size (in)
   !> @param Ndim: data set dimensionality (not used if nogeo=1)
   !> @param Locations: coordinates used for clustering (not used if nogeo=1)
   !> @param nns: nearest neighbours provided by user (referenced if nogeo=3 or 4)
   !> @param nlevel: the number of top levels that have been ordered (in)
   !> @param tree: the order tree provided by the caller, if incomplete, the init routine will make it complete (inout)
   !> @param Permutation: return the permutation vector new2old (indexed from 1) (out)
   !> @param N_loc: number of local row/column indices (out)
   !> @param bmat_Cptr: the structure containing BPACK (out)
   !> @param option_Cptr: the structure containing option (in)
   !> @param stats_Cptr: the structure containing statistics (inout)
   !> @param msh_Cptr: the structure containing points and ordering information (out)
   !> @param ker_Cptr: the structure containing kernel quantities (out)
   !> @param ptree_Cptr: the structure containing process tree (in)
   !> @param C_FuncZmn: the C_pointer to user-provided function to sample mn^th entry of the matrix
   !> @param C_FuncZmnBlock: the C_pointer to user-provided function to sample a list of intersections of entries of the matrix
   !> @param C_QuantApp: the C_pointer to user-defined quantities required to for entry evaluation,sampling,distance and compressibility test (in)
   subroutine C_BPACK_Construct_Init_Gram(N, Ndim, Locations, nns, nlevel, tree, Permutation, N_loc, bmat_Cptr, option_Cptr, stats_Cptr, msh_Cptr, ker_Cptr, ptree_Cptr, C_FuncZmn, C_FuncZmnBlock, C_QuantApp) bind(c, name="c_bpack_construct_init_gram")
      implicit none
      integer N, Ndim
      real(kind=8) Locations(*)
      integer nns(*)
      real(kind=8) para
      real(kind=8) tolerance, h, lam
      integer Primary_block, nn, mm, MyID_old, Maxlevel, give, need
      integer i, j, k, ii, edge, threads_num, nth, Dimn, nmpi, ninc, acam
      real(kind=8), parameter :: BPACK_cd = 299792458d0
      integer, allocatable:: groupmembers(:)
      integer nlevel, level
      integer Permutation(N), tree(*)
      integer N_loc
      ! type(matricesblock), pointer :: blocks_i
      integer groupm
      type(c_ptr) :: bmat_Cptr
      type(c_ptr) :: option_Cptr
      type(c_ptr) :: stats_Cptr
      type(c_ptr) :: msh_Cptr
      type(c_ptr) :: ker_Cptr
      type(c_ptr) :: ptree_Cptr
      type(c_ptr), intent(in), target :: C_QuantApp
      type(c_funptr), intent(in), value, target :: C_FuncZmn
      type(c_funptr), intent(in), value, target :: C_FuncZmnBlock

      type(Hoption), pointer::option
      type(Hstat), pointer::stats
      type(mesh), pointer::msh
      type(kernelquant), pointer::ker
      type(Bmatrix), pointer::bmat
      type(proctree), pointer::ptree
      integer seed_myid(50)
      integer times(8)
      real(kind=8) t1, t2, x, y, z, r, theta, phi
      real(kind=8):: Memory = 0d0, error
      character(len=1024)  :: strings
      integer(kind=8)::idx,kk,knn

      call c_f_pointer(option_Cptr, option)
      call c_f_pointer(stats_Cptr, stats)
      call c_f_pointer(ptree_Cptr, ptree)

      call assert(option%xyzsort == TM_GRAM, 'only gram distance based clustering is supported in this interface')

      !>**** allocate BPACK solver structures
      allocate (bmat)
      ! allocate(option)
      ! allocate(stats)
      allocate (msh)
      allocate (ker)

      stats%Flop_Fill = 0
      stats%Time_Fill = 0
      stats%Time_Entry = 0
      stats%Time_Entry_Traverse = 0
      stats%Time_Entry_BF = 0
      stats%Time_Entry_Comm = 0
#ifdef HAVE_MPI
      if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) 'NUMBER_MPI=', ptree%nproc
#endif
      threads_num = 1
      CALL getenv("OMP_NUM_THREADS", strings)
      strings = TRIM(strings)
      if (LEN_TRIM(strings) > 0) then
         read (strings, *) threads_num
      endif
      if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) 'OMP_NUM_THREADS=', threads_num
#ifdef HAVE_OPENMP
      call OMP_set_num_threads(threads_num)
#endif

      !>**** create a random seed
      ! call DATE_AND_TIME(values=times)     ! Get the current time
      ! seed_myid(1) = times(4)*(360000*times(5) + 6000*times(6) + 100*times(7) + times(8))
      ! seed_myid(1) = myid*1000
      ! call RANDOM_SEED(PUT=seed_myid)
      call init_random_seed()

      if (ptree%MyID == Main_ID .and. option%verbosity >= 0) then
         write (*, *) "BPACK_BUTTERFLY_SOLVER"
         write (*, *) "   "
      endif

      !>**** register the user-defined function and type in ker
      ker%C_QuantApp => C_QuantApp
      ker%C_FuncZmn => C_FuncZmn
      ker%C_FuncZmnBlock => C_FuncZmnBlock

      msh%Nunk = N

      t1 = MPI_Wtime()

      if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) "User-supplied kernel:"
      Maxlevel = nlevel
      allocate (msh%pretree(2**Maxlevel))

      msh%pretree(1:2**Maxlevel) = tree(1:2**Maxlevel)

      !>**** make 0-element node a 1-element node

      ! write(*,*)'before adjustment:',msh%pretree
      call assert(N>=2**Maxlevel,'The incomplete tree cannot be made complete. Try decreasing tree levels')
      need = 0
      do ii = 1, 2**Maxlevel
         if (msh%pretree(ii) == 0) need = need + 1
      enddo
      do while (need > 0)
         give = ceiling_safe(need/dble(2**Maxlevel - need))
         do ii = 1, 2**Maxlevel
            nn = msh%pretree(ii)
            if (nn > 1) then
               msh%pretree(ii) = msh%pretree(ii) - min(min(nn - 1, give), need)
               need = need - min(min(nn - 1, give), need)
            endif
         enddo
      enddo
      do ii = 1, 2**Maxlevel
         if (msh%pretree(ii) == 0) msh%pretree(ii) = 1
      enddo
      ! write(*,*)'after adjustment:',msh%pretree
      tree(1:2**Maxlevel) = msh%pretree(1:2**Maxlevel)

      !>**** the geometry points are provided by user
      if (option%nogeo == 0 .or. option%nogeo == 4) then
         if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) "User-supplied kernel requiring reorder:"
         Dimn = Ndim
         allocate (msh%xyz(Dimn, 1:msh%Nunk))
         ii = 0
         do edge = 1, msh%Nunk
            msh%xyz(1:Dimn, edge) = Locations(ii + 1:ii + Dimn)
            ii = ii + Dimn
         enddo
      endif

      if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) "    "
      t2 = MPI_Wtime()

      t1 = MPI_Wtime()
      if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) "Hierarchical format......"
      call Cluster_partition(bmat, option, msh, ker, stats, ptree)
      call BPACK_structuring(bmat, option, msh, ker, ptree, stats)
      if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) "Hierarchical format finished"
      if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) "    "
      t2 = MPI_Wtime()

      if ((option%nogeo == 3 .or. option%nogeo == 4) .and. option%knn > 0) then
         allocate (msh%nns(msh%Nunk, option%knn))
         do ii = 1, msh%Nunk
         do kk = 1, option%knn
            knn = option%knn
            idx=kk + (msh%new2old(ii) - 1)*knn

            if (nns(idx) /= 0) then
               msh%nns(ii, kk) = msh%old2new(nns(idx))
            else
               msh%nns(ii, kk) = 0
            endif
         enddo
         enddo
      endif

      !>**** return the permutation vector
      N_loc = msh%idxe - msh%idxs + 1
      if (ptree%MyID == Main_ID) then
         do edge = 1, N
            Permutation(edge) = msh%new2old(edge)
         enddo
      endif

      !>**** return the C address of BPACK structures to C caller
      bmat_Cptr = c_loc(bmat)
      option_Cptr = c_loc(option)
      stats_Cptr = c_loc(stats)
      msh_Cptr = c_loc(msh)
      ker_Cptr = c_loc(ker)
      ptree_Cptr = c_loc(ptree)

   end subroutine C_BPACK_Construct_Init_Gram

!>**** C interface of matrix construction via blackbox matvec
   !> @param bmat_Cptr: the structure containing BPACK (inout)
   !> @param option_Cptr: the structure containing option (in)
   !> @param stats_Cptr: the structure containing statistics (inout)
   !> @param msh_Cptr: the structure containing points and ordering information (in)
   !> @param ker_Cptr: the structure containing kernel quantities (inout)
   !> @param ptree_Cptr: the structure containing process tree (in)
   !> @param C_FuncHMatVec: the C_pointer to user-provided function to multiply A and A* with vectors (in)
   !> @param C_QuantApp: the C_pointer to user-defined quantities required to for entry evaluation,sampling,distance and compressibility test (in)
   subroutine C_BPACK_Construct_Matvec_Compute(bmat_Cptr, option_Cptr, stats_Cptr, msh_Cptr, ker_Cptr, ptree_Cptr, C_FuncHMatVec, C_QuantApp) bind(c, name="c_bpack_construct_matvec_compute")
      implicit none

      real(kind=8) para
      real(kind=8) tolerance, h, lam
      integer Primary_block, nn, mm, MyID_old, Maxlevel, give, need
      integer i, j, k, ii, edge, threads_num, nth, Dimn, nmpi, ninc, acam
      real(kind=8), parameter :: BPACK_cd = 299792458d0
      integer, allocatable:: groupmembers(:)
      integer level
      ! type(matricesblock), pointer :: blocks_i
      integer groupm
      type(c_ptr) :: bmat_Cptr
      type(c_ptr) :: option_Cptr
      type(c_ptr) :: stats_Cptr
      type(c_ptr) :: msh_Cptr
      type(c_ptr) :: ker_Cptr
      type(c_ptr) :: ptree_Cptr
      type(c_ptr), intent(in), target :: C_QuantApp
      type(c_funptr), intent(in), value, target :: C_FuncHMatVec

      type(Hoption), pointer::option
      type(Hstat), pointer::stats
      type(mesh), pointer::msh
      type(kernelquant), pointer::ker
      type(Bmatrix), pointer::bmat
      type(proctree), pointer::ptree
      integer seed_myid(50)
      integer times(8)
      real(kind=8) t1, t2, x, y, z, r, theta, phi
      real(kind=8):: Memory = 0d0, error
      character(len=1024)  :: strings

      call c_f_pointer(option_Cptr, option)
      call c_f_pointer(stats_Cptr, stats)
      call c_f_pointer(ptree_Cptr, ptree)
      call c_f_pointer(bmat_Cptr, bmat)
      call c_f_pointer(msh_Cptr, msh)
      call c_f_pointer(ker_Cptr, ker)

      !>**** register the user-defined function and type in ker
      ker%C_QuantApp => C_QuantApp
      ker%C_FuncHMatVec => C_FuncHMatVec

      !>**** computation of the construction phase
      option%less_adapt=0
      call BPACK_construction_Matvec(bmat, matvec_user_C, Memory, error, option, stats, ker, ptree, msh)
      option%less_adapt=1
      !>**** return the C address of BPACK structures to C caller
      bmat_Cptr = c_loc(bmat)
      option_Cptr = c_loc(option)
      stats_Cptr = c_loc(stats)
      msh_Cptr = c_loc(msh)
      ker_Cptr = c_loc(ker)
      ptree_Cptr = c_loc(ptree)

   end subroutine C_BPACK_Construct_Matvec_Compute

!>**** C interface of BP construction from existing row/column meshes.
   !> Same argument layout as C_BF_Construct_Init, but returns a BP handle.
   !> Supported formats: HODLR (one BF/LR block), HMAT, HSS, and BLR.
   !> nnsr/nnsc use reordered, 1-based opposite-axis indices, with 0 for missing
   !> neighbours, packed as (knn,M)/(knn,N). Referenced only for nogeo=3/4, knn>0.
   !> Entry/distance callbacks use signed indices: +row, -column, both 1-based
   !> within the respective reordered meshes (the same convention as C_BF_*).
   !> msh/ker are new handles; mshr/mshc remain owned by the caller.
   subroutine C_BP_Construct_Init(M, N, M_loc, N_loc, nnsr, nnsc, mshr_Cptr, mshc_Cptr, bp_Cptr, option_Cptr, stats_Cptr, msh_Cptr, ker_Cptr, ptree_Cptr, C_FuncDistmn, C_FuncNearFar, C_QuantApp) bind(c, name="c_bp_construct_init")
      implicit none
      integer :: M, N, M_loc, N_loc, nnsr(*), nnsc(*)
      type(c_ptr) :: mshr_Cptr, mshc_Cptr, bp_Cptr, option_Cptr, stats_Cptr
      type(c_ptr) :: msh_Cptr, ker_Cptr, ptree_Cptr
      type(c_ptr), intent(in), target :: C_QuantApp
      type(c_funptr), intent(in), value :: C_FuncDistmn, C_FuncNearFar
      type(C_BP_handle), pointer :: handle
      type(Hoption), pointer :: option
      type(Hstat), pointer :: stats
      type(mesh), pointer :: msh, mshr, mshc
      type(kernelquant), pointer :: ker
      type(proctree), pointer :: ptree
      integer, allocatable :: nns_m(:, :), nns_n(:, :)

      call c_f_pointer(option_Cptr, option)
      call c_f_pointer(stats_Cptr, stats)
      call c_f_pointer(ptree_Cptr, ptree)
      call c_f_pointer(mshr_Cptr, mshr)
      call c_f_pointer(mshc_Cptr, mshc)
      call assert(option%format == HODLR .or. option%format == HMAT .or. option%format == HSS .or. option%format == BLR, &
                  'C_BP_Construct_Init supports only HODLR, HMAT, HSS, and BLR')
      call assert(option%cpp == 1, 'C_BP_Construct_Init requires option cpp=1')
      call assert(M > 0 .and. N > 0, 'C_BP_Construct_Init requires positive dimensions')
      allocate(handle, msh, ker)
      handle%format = option%format
      handle%dist = C_FuncDistmn
      handle%nearfar = C_FuncNearFar
      ! C_QuantApp follows the existing callback ABI: it aliases the user object,
      ! whose address is passed through unchanged to the C callbacks.
      ker%C_QuantApp => C_QuantApp
      if (option%nogeo == 2) then
         ker%C_FuncDistmn => handle%dist
         ker%C_FuncNearFar => handle%nearfar
      endif
      if ((option%nogeo == 3 .or. option%nogeo == 4) .and. option%knn > 0) then
         allocate(nns_m(option%knn, M), nns_n(option%knn, N))
         nns_m = reshape(nnsr(1:option%knn*M), shape(nns_m))
         nns_n = reshape(nnsc(1:option%knn*N), shape(nns_n))
      endif
      call init_random_seed()
      call BP_Construct_Init_from_mshrc(M, N, M_loc, N_loc, mshr, mshc, handle%BP, option, stats, msh, ker, ptree, nns_m, nns_n)
      bp_Cptr = c_loc(handle)
      msh_Cptr = c_loc(msh)
      ker_Cptr = c_loc(ker)
   end subroutine C_BP_Construct_Init

!>**** C interface of BP construction via entry evaluation/extraction.
   !> option%format must match initialization. Use a fresh stats handle for each
   !> BP construction, as in the standalone BF examples. C_QuantApp must remain live.
   subroutine C_BP_Construct_Element_Compute(bp_Cptr, option_Cptr, stats_Cptr, msh_Cptr, ker_Cptr, ptree_Cptr, C_FuncZmn, C_FuncZmnBlock, C_QuantApp) bind(c, name="c_bp_construct_element_compute")
      implicit none
      type(c_ptr) :: bp_Cptr, option_Cptr, stats_Cptr, msh_Cptr, ker_Cptr, ptree_Cptr
      type(c_ptr), intent(in), target :: C_QuantApp
      type(c_funptr), intent(in), value :: C_FuncZmn, C_FuncZmnBlock
      type(C_BP_handle), pointer :: handle
      type(Hoption), pointer :: option
      type(Hstat), pointer :: stats
      type(mesh), pointer :: msh
      type(kernelquant), pointer :: ker
      type(proctree), pointer :: ptree

      call c_f_pointer(bp_Cptr, handle)
      call c_f_pointer(option_Cptr, option)
      call c_f_pointer(stats_Cptr, stats)
      call c_f_pointer(msh_Cptr, msh)
      call c_f_pointer(ker_Cptr, ker)
      call c_f_pointer(ptree_Cptr, ptree)
      call assert(option%format == handle%format, 'C_BP_Construct_Element_Compute: format changed after initialization')
      handle%entry = C_FuncZmn
      handle%entries = C_FuncZmnBlock
      ker%C_QuantApp => C_QuantApp
      ker%C_FuncZmn => handle%entry
      ker%C_FuncZmnBlock => handle%entries
      call BP_Construct_Element_Compute(handle%BP, option, stats, msh, ker, ptree)
   end subroutine C_BP_Construct_Element_Compute

!>**** C interface of BF construction via blackbox matvec or entry extraction
   !> @param M,N: matrix size (in)
   !> @param M_loc,N_loc: number of local row/column indices (out)
   !> @param nnsr: (DIM knn*M) nearest neighbours(indexed from 1 to N) for each row (from 1 to M) provided by user (referenced if nogeo=3 or 4)
   !> @param nnsc: (DIM knn*N) nearest neighbours(indexed from 1 to M) for each column (from 1 to N) provided by user (referenced if nogeo=3 or 4)
   !> @param bf_Cptr: the structure containing the block (out)
   !> @param option_Cptr: the structure containing option (in)
   !> @param stats_Cptr: the structure containing statistics (inout)
   !> @param msh_Cptr: the structure containing points and ordering information combined from mshr_Cptr and mshc_Cptr (out)
   !> @param mshr_Cptr: the structure containing points and ordering information for the row dimension (in)
   !> @param mshc_Cptr: the structure containing points and ordering information for the column dimension (in)
   !> @param ker_Cptr: the structure containing kernel quantities (out)
   !> @param ptree_Cptr: the structure containing process tree (in)
   !> @param C_FuncDistmn: the C_pointer to user-provided function to compute distance between any row and column of the matrix
   !> @param C_FuncNearFar: the C_pointer to user-provided function to determine whether a block (in permuted order) is compressible or not
   !> @param C_QuantApp: the C_pointer to user-defined quantities required to for entry evaluation,sampling,distance and compressibility test (in)
!>**** The rank that owns butterfly block (index_i, index_j) at a level, and
   !> this rank's id in the block's process group: what BF_exchange_matvec's
   !> destination rule needs (GetBlockPID), exposed so a caller mirroring the
   !> exchange uses the same answer rather than its own copy of the rule.
   !> `mode` is 'R' or 'C'.  Returns a zero-based rank within the block's
   !> communicator, or -1 when the block has no owner here.
   subroutine C_BF_Get_Block_PID(bf_Cptr, ptree_Cptr, level, index_i, index_j, mode, pid, myid, nproc) bind(c, name="c_bf_get_block_pid")
      implicit none
      type(c_ptr), value :: bf_Cptr, ptree_Cptr
      integer, value :: level, index_i, index_j
      character(kind=c_char), value :: mode
      integer :: pid, myid, nproc
      type(matrixblock), pointer :: blocks
      type(proctree), pointer :: ptree
      integer :: pgno_sub

      call c_f_pointer(bf_Cptr, blocks)
      call c_f_pointer(ptree_Cptr, ptree)
      nproc = ptree%pgrp(blocks%pgno)%nproc
      myid = ptree%MyID - ptree%pgrp(blocks%pgno)%head
      pgno_sub = -1
      call GetBlockPID(ptree, blocks%pgno, level, blocks%level_butterfly, &
                       index_i, index_j, mode, pgno_sub)
      if (pgno_sub < 0) then
         pid = -1
      else
         pid = ptree%pgrp(pgno_sub)%head - ptree%pgrp(blocks%pgno)%head
      endif
   end subroutine C_BF_Get_Block_PID

   !>**** A butterfly block's own communicator, and whether this rank heads
   !> its sub-group of the block.  BF_exchange_matvec sends a block only from
   !> the head of the sub-group that holds it (the other ranks of the
   !> sub-group hold the same copy) and exchanges on the block's
   !> communicator, so a caller mirroring the exchange needs both; both are
   !> properties of the block alone, not of an index pair.
   subroutine C_BF_Get_Sub_Head(bf_Cptr, ptree_Cptr, is_head, comm, nproc) bind(c, name="c_bf_get_sub_head")
      implicit none
      type(c_ptr), value :: bf_Cptr, ptree_Cptr
      integer :: is_head, comm, nproc
      type(matrixblock), pointer :: blocks
      type(proctree), pointer :: ptree
      integer :: pgno_sub_mine

      call c_f_pointer(bf_Cptr, blocks)
      call c_f_pointer(ptree_Cptr, ptree)
      call GetPgno_Sub(ptree, blocks%pgno, blocks%level_butterfly, pgno_sub_mine)
      is_head = 0
      if (ptree%pgrp(pgno_sub_mine)%head == ptree%MyID) is_head = 1
      comm = ptree%pgrp(blocks%pgno)%Comm
      nproc = ptree%pgrp(blocks%pgno)%nproc
   end subroutine C_BF_Get_Sub_Head

   !>**** Where each block of a sweep level's local grid must be sent, as
   !> BF_exchange_matvec decides it: the whole rule in one call, so a caller
   !> mirroring the exchange elsewhere (GPU_BACKEND/bf_gpu) holds no copy of
   !> it.  `mode` and `collect` are that routine's own arguments; the grid is
   !> described by its ranges, as GetLocalBlockRange returns them.
   !> `pid((ii-1)*nc + jj)` is the zero-based rank in the block's
   !> communicator that block (ii, jj) goes to, or -1 when this rank does not
   !> send it - either because it is already in place or because this rank is
   !> not the head of the sub-group holding it.
   subroutine C_BF_Get_Exchange_Dest(bf_Cptr, ptree_Cptr, level, mode, collect, nr, nc, &
                                     idx_r, inc_r, idx_c, inc_c, pid) bind(c, name="c_bf_get_exchange_dest")
      implicit none
      type(c_ptr), value :: bf_Cptr, ptree_Cptr
      integer, value :: level, nr, nc, idx_r, inc_r, idx_c, inc_c
      character(kind=c_char), value :: mode, collect
      integer :: pid(*)
      type(matrixblock), pointer :: blocks
      type(proctree), pointer :: ptree
      integer :: ii, jj, index_i, index_j, index_i0, index_j0, pgno_sub, pgno_sub_mine, dest
      integer :: level_butterfly
      character :: modetrans

      call c_f_pointer(bf_Cptr, blocks)
      call c_f_pointer(ptree_Cptr, ptree)
      level_butterfly = blocks%level_butterfly
      if (mode == 'R') modetrans = 'C'
      if (mode == 'C') modetrans = 'R'
      call GetPgno_Sub(ptree, blocks%pgno, level_butterfly, pgno_sub_mine)

      do ii = 1, nr
      do jj = 1, nc
         index_i = (ii - 1)*inc_r + idx_r
         index_j = (jj - 1)*inc_c + idx_c
         if (collect == 'R') then ! pair-wise reduction
            if (mode == 'R') then
               index_i0 = floor_safe((index_i - 1)/2d0) + 1
               index_j0 = 2*index_j - mod(index_i, 2)
            elseif (mode == 'C') then
               index_i0 = 2*index_i - mod(index_j, 2)
               index_j0 = floor_safe((index_j - 1)/2d0) + 1
            endif
            call GetBlockPID(ptree, blocks%pgno, level, level_butterfly, index_i0, index_j0, modetrans, pgno_sub)
         elseif (collect == 'B') then ! pair-wise broadcast
            if (mode == 'R') then
               index_j0 = index_j + 2*mod(index_j, 2) - 1
               index_i0 = index_i
            elseif (mode == 'C') then
               index_i0 = index_i + 2*mod(index_i, 2) - 1
               index_j0 = index_j
            endif
            call GetBlockPID(ptree, blocks%pgno, level, level_butterfly, index_i0, index_j0, mode, pgno_sub)
         endif
         dest = -1
         if (pgno_sub > 0) then
            if (ptree%pgrp(pgno_sub)%head /= ptree%MyID .and. ptree%pgrp(pgno_sub_mine)%head == ptree%MyID) then
               dest = ptree%pgrp(pgno_sub)%head - ptree%pgrp(blocks%pgno)%head
            endif
         endif
         pid((ii - 1)*nc + jj) = dest
      enddo
      enddo
   end subroutine C_BF_Get_Exchange_Dest

   !>**** The vector ranges a butterfly sweep uses at each level, as
   !> GetLocalBlockRange computes them, so a caller mirroring the sweep does
   !> not reimplement that logic.  `dir` is 'R' for the half below level_half
   !> and 'C' for the half above it; the arrays take level_butterfly + 2
   !> entries, index l holding the range at sweep level l.
   subroutine C_BF_Get_Vec_Ranges(bf_Cptr, ptree_Cptr, dir, idx_r, inc_r, nr, idx_c, inc_c, nc) bind(c, name="c_bf_get_vec_ranges")
      implicit none
      type(c_ptr), value :: bf_Cptr, ptree_Cptr
      character(kind=c_char), value :: dir
      integer :: idx_r(*), inc_r(*), nr(*), idx_c(*), inc_c(*), nc(*)
      type(matrixblock), pointer :: blocks
      type(proctree), pointer :: ptree
      integer :: l, ir, er, n_r, ic, ec, n_c

      call c_f_pointer(bf_Cptr, blocks)
      call c_f_pointer(ptree_Cptr, ptree)
      do l = 0, blocks%level_butterfly + 1
         call GetLocalBlockRange(ptree, blocks%pgno, l, blocks%level_butterfly, &
                                 ir, er, n_r, ic, ec, n_c, dir)
         idx_r(l + 1) = ir; inc_r(l + 1) = er; nr(l + 1) = n_r
         idx_c(l + 1) = ic; inc_c(l + 1) = ec; nc(l + 1) = n_c
      enddo
   end subroutine C_BF_Get_Vec_Ranges

   !>**** Where each block of a sweep level goes in the row/column
   !> redistribution at the sweep's midpoint, as BF_all2all_vec_n_ker decides
   !> it for `kerflag = 0` (vector blocks).  Same shape as
   !> C_BF_Get_Exchange_Dest, and the same convention: `pid((ii-1)*nc + jj)` is
   !> the zero-based rank in the block's communicator, or -1 when this rank
   !> does not send the block.  `level` is the SOURCE level in the source
   !> ordering and `mode_new` the destination ordering; the target level
   !> follows from them, as it does there.  The grid described by the ranges is
   !> the source grid.
   !>
   !> Unlike the pair-wise exchange this one has a single producer per target
   !> block (the Fortran asserts it) and so assigns rather than accumulates; a
   !> caller that zeroes its target level first can use one accumulating
   !> unpack for both.
   subroutine C_BF_Get_All2all_Dest(bf_Cptr, ptree_Cptr, level, mode_new, nr, nc, &
                                    idx_r, inc_r, idx_c, inc_c, pid) bind(c, name="c_bf_get_all2all_dest")
      implicit none
      type(c_ptr), value :: bf_Cptr, ptree_Cptr
      integer, value :: level, nr, nc, idx_r, inc_r, idx_c, inc_c
      character(kind=c_char), value :: mode_new
      integer :: pid(*)
      type(matrixblock), pointer :: blocks
      type(proctree), pointer :: ptree
      integer :: ii, jj, index_i, index_j, pgno_sub, pgno_sub_mine, dest
      integer :: level_butterfly, level_new

      call c_f_pointer(bf_Cptr, blocks)
      call c_f_pointer(ptree_Cptr, ptree)
      level_butterfly = blocks%level_butterfly
      ! mode_new and level_new determine the block range in the new mode
      if (mode_new == 'R') then
         level_new = max(level - 1, 0)
      else
         level_new = min(level + 1, level_butterfly + 1)
      endif
      call GetPgno_Sub(ptree, blocks%pgno, level_butterfly, pgno_sub_mine)

      do ii = 1, nr
      do jj = 1, nc
         index_i = (ii - 1)*inc_r + idx_r
         index_j = (jj - 1)*inc_c + idx_c
         call GetBlockPID(ptree, blocks%pgno, level_new, level_butterfly, index_i, index_j, mode_new, pgno_sub)
         dest = -1
         if (pgno_sub > 0) then
            if (ptree%pgrp(pgno_sub_mine)%head == ptree%MyID) then
               dest = ptree%pgrp(pgno_sub)%head - ptree%pgrp(blocks%pgno)%head
            endif
         endif
         pid((ii - 1)*nc + jj) = dest
      enddo
      enddo
   end subroutine C_BF_Get_All2all_Dest

   !>**** The target grid of that redistribution: GetLocalBlockRange at the
   !> level and ordering C_BF_Get_All2all_Dest sends to, which is also what the
   !> level's descriptors become afterwards.
   subroutine C_BF_Get_All2all_Range(bf_Cptr, ptree_Cptr, level, mode_new, &
                                     idx_r, inc_r, nr, idx_c, inc_c, nc) bind(c, name="c_bf_get_all2all_range")
      implicit none
      type(c_ptr), value :: bf_Cptr, ptree_Cptr
      integer, value :: level
      character(kind=c_char), value :: mode_new
      integer :: idx_r, inc_r, nr, idx_c, inc_c, nc
      type(matrixblock), pointer :: blocks
      type(proctree), pointer :: ptree
      integer :: level_butterfly, level_new

      call c_f_pointer(bf_Cptr, blocks)
      call c_f_pointer(ptree_Cptr, ptree)
      level_butterfly = blocks%level_butterfly
      if (mode_new == 'R') then
         level_new = max(level - 1, 0)
      else
         level_new = min(level + 1, level_butterfly + 1)
      endif
      call GetLocalBlockRange(ptree, blocks%pgno, level_new, level_butterfly, &
                              idx_r, inc_r, nr, idx_c, inc_c, nc, mode_new)
   end subroutine C_BF_Get_All2all_Range

   !>**** The sub-group that owns one block of a level: its size, its
   !> communicator and whether this rank heads it.  The 'N' sweep's last step
   !> broadcasts the single vector block inside that sub-group before applying
   !> U when the sub-group spans more than one rank, so a caller mirroring the
   !> sweep needs the same three answers.
   subroutine C_BF_Get_Block_Group(bf_Cptr, ptree_Cptr, level, index_i, index_j, mode, &
                                   nproc, comm, is_head) bind(c, name="c_bf_get_block_group")
      implicit none
      type(c_ptr), value :: bf_Cptr, ptree_Cptr
      integer, value :: level, index_i, index_j
      character(kind=c_char), value :: mode
      integer :: nproc, comm, is_head
      type(matrixblock), pointer :: blocks
      type(proctree), pointer :: ptree
      integer :: pgno_sub

      call c_f_pointer(bf_Cptr, blocks)
      call c_f_pointer(ptree_Cptr, ptree)
      pgno_sub = -1
      call GetBlockPID(ptree, blocks%pgno, level, blocks%level_butterfly, &
                       index_i, index_j, mode, pgno_sub)
      ! nproc 0 says there is no such sub-group; comm then holds the block's
      ! own communicator rather than a null handle, so a caller that ignores
      ! nproc still has something valid
      nproc = 0
      comm = ptree%pgrp(blocks%pgno)%Comm
      is_head = 0
      if (pgno_sub > 0) then
         nproc = ptree%pgrp(pgno_sub)%nproc
         comm = ptree%pgrp(pgno_sub)%Comm
         if (ptree%pgrp(pgno_sub)%head == ptree%MyID) is_head = 1
      endif
   end subroutine C_BF_Get_Block_Group

   !>**** The vector-level ranges of a butterfly matvec sweep, exactly as
   !> BF_block_MVP_dat_nonbatch sets them, for a caller that mirrors the sweep
   !> elsewhere (GPU_BACKEND/bf_gpu).  C_BF_Get_Vec_Ranges returns the raw
   !> GetLocalBlockRange output, which is the KERNEL grid; this returns the
   !> VECTOR grid, which differs from it in two ways that matter:
   !>
   !>   * below the sweep's midpoint a rank that owns a single block column
   !>     ('N') or row ('T') widens its range to the pair, so the pair-wise
   !>     broadcast of BF_exchange_matvec has somewhere to put the partner;
   !>   * above the midpoint the ranges are converted from the column-wise
   !>     kernel grid to the row-wise output grid ('N'), or the reverse ('T').
   !>
   !> The arrays take level_butterfly + 3 entries, index l holding the range
   !> of BFvec%vec(l).  `chara` is 'N' or 'T', as the sweep takes it.  A level
   !> this rank holds nothing at comes back with nr or nc zero.
   !>
   !> This is a transcription of the sweep's own arithmetic, so it can drift
   !> from it.  What catches a drift is bf_gpu_test/bf_roundtrip, which
   !> compares the GPU sweep's result against BF_block_MVP_dat at several rank
   !> counts: a wrong range gives a wrong product, not a plausible one.
   subroutine C_BF_Get_MVP_Vec_Ranges(bf_Cptr, ptree_Cptr, chara, idx_r, inc_r, nr, idx_c, inc_c, nc) &
      bind(c, name="c_bf_get_mvp_vec_ranges")
      implicit none
      type(c_ptr), value :: bf_Cptr, ptree_Cptr
      character(kind=c_char), value :: chara
      integer :: idx_r(*), inc_r(*), nr(*), idx_c(*), inc_c(*), nc(*)
      type(matrixblock), pointer :: blocks
      type(proctree), pointer :: ptree
      integer :: level, level_butterfly, level_half, lv
      integer :: ir, er, n_r, ic, ec, n_c, ir0, er0, n_r0, ic0, ec0, n_c0

      call c_f_pointer(bf_Cptr, blocks)
      call c_f_pointer(ptree_Cptr, ptree)
      level_butterfly = blocks%level_butterfly
      level_half = blocks%level_half
      do lv = 1, level_butterfly + 3
         idx_r(lv) = 1; inc_r(lv) = 1; nr(lv) = 0
         idx_c(lv) = 1; inc_c(lv) = 1; nc(lv) = 0
      enddo

      if (chara == 'N') then
         ! vec(0): the input, partitioned as ButterflyV is
         idx_r(1) = 1; inc_r(1) = 1; nr(1) = 1
         idx_c(1) = blocks%ButterflyV%idx
         inc_c(1) = blocks%ButterflyV%inc
         nc(1) = blocks%ButterflyV%nblk_loc

         do level = 0, level_half
            call GetLocalBlockRange(ptree, blocks%pgno, level, level_butterfly, ir, er, n_r, ic, ec, n_c, 'R')
            if (n_r > 0 .and. n_c > 0) then
               if (level_half /= level) then ! the last level doesn't double block columns
               if (n_c == 1 .and. 2**(level_butterfly - level) > 1) then
                  n_c = 2
                  ic = ic - 1 + mod(ic, 2)
               endif
               endif
            endif
            lv = level + 2
            idx_r(lv) = ir; inc_r(lv) = er; nr(lv) = n_r
            idx_c(lv) = ic; inc_c(lv) = ec; nc(lv) = n_c
         enddo

         do level = level_half + 1, level_butterfly + 1
            call GetLocalBlockRange(ptree, blocks%pgno, level, level_butterfly, ir0, er0, n_r0, ic0, ec0, n_c0, 'C')
            ! column-wise kernel ranges to row-wise output vector ranges
            if (level /= 0 .and. level /= level_butterfly + 1) then
               ir = ir0*2 - 1
               n_r = n_r0*2
               er = er0
               ic = ceiling_safe(ic0/2d0)
               if (ec0 > 1) then
                  n_c = n_c0
               else
                  n_c = ceiling_safe(n_c0/2d0)
               endif
               ec = ceiling_safe(ec0/2d0)
            else
               ir = ir0; n_r = n_r0; er = er0
               ic = ic0; n_c = n_c0; ec = ec0
            endif
            lv = level + 2
            idx_r(lv) = ir; inc_r(lv) = er; nr(lv) = n_r
            idx_c(lv) = ic; inc_c(lv) = ec; nc(lv) = n_c
         enddo

      elseif (chara == 'T' .or. chara == 'C') then
         ! vec(0): the input, partitioned as ButterflyU is
         idx_r(1) = blocks%ButterflyU%idx
         inc_r(1) = blocks%ButterflyU%inc
         nr(1) = blocks%ButterflyU%nblk_loc
         idx_c(1) = 1; inc_c(1) = 1; nc(1) = 1

         do level = level_butterfly + 1, level_half + 1, -1
            call GetLocalBlockRange(ptree, blocks%pgno, level, level_butterfly, ir, er, n_r, ic, ec, n_c, 'C')
            if (n_r > 0 .and. n_c > 0) then
               if (level_half + 1 /= level) then ! the last level doesn't double block rows
               if (n_r == 1 .and. 2**(level - 1) > 1) then
                  n_r = 2
                  ir = ir - 1 + mod(ir, 2)
               endif
               endif
            endif
            lv = level_butterfly - level + 3
            idx_r(lv) = ir; inc_r(lv) = er; nr(lv) = n_r
            idx_c(lv) = ic; inc_c(lv) = ec; nc(lv) = n_c
         enddo

         do level = level_half, 0, -1
            call GetLocalBlockRange(ptree, blocks%pgno, level, level_butterfly, ir0, er0, n_r0, ic0, ec0, n_c0, 'R')
            ! row-wise kernel ranges to column-wise output vector ranges
            if (level /= 0 .and. level /= level_butterfly + 1) then
               ir = ceiling_safe(ir0/2d0)
               if (er0 > 1) then
                  n_r = n_r0
               else
                  n_r = ceiling_safe(n_r0/2d0)
               endif
               er = ceiling_safe(er0/2d0)
               ic = ic0*2 - 1
               n_c = n_c0*2
               ec = ec0
            else
               ir = ir0; n_r = n_r0; er = er0
               ic = ic0; n_c = n_c0; ec = ec0
            endif
            lv = level_butterfly - level + 3
            idx_r(lv) = ir; inc_r(lv) = er; nr(lv) = n_r
            idx_c(lv) = ic; inc_c(lv) = ec; nc(lv) = n_c
         enddo
      endif
   end subroutine C_BF_Get_MVP_Vec_Ranges

   !>**** The factor layout of a butterfly block, for a caller that mirrors it
   !> elsewhere (GPU_BACKEND/bf_gpu).  Two steps: the sizes first, so the
   !> caller can allocate, then the per-level ranges and the per-block shapes
   !> and addresses.  The levels are given in the order the 'N' sweep uses
   !> them: V, then ButterflyKerl(1..level_butterfly), then U.
   !> @param nlevels: level_butterfly + 2
   !> @param nblocks: the blocks of every level, summed
   subroutine C_BF_Get_Layout(bf_Cptr, level_butterfly, level_half, M, N, M_loc, N_loc, nlevels, nblocks) bind(c, name="c_bf_get_layout")
      implicit none
      type(c_ptr), value :: bf_Cptr
      integer :: level_butterfly, level_half, M, N, M_loc, N_loc, nlevels, nblocks
      type(matrixblock), pointer :: blocks
      integer :: l

      call c_f_pointer(bf_Cptr, blocks)
      level_butterfly = blocks%level_butterfly
      level_half = blocks%level_half
      M = blocks%M; N = blocks%N
      M_loc = blocks%M_loc; N_loc = blocks%N_loc
      nlevels = level_butterfly + 2
      nblocks = blocks%ButterflyV%nblk_loc + blocks%ButterflyU%nblk_loc
      do l = 1, level_butterfly
         nblocks = nblocks + blocks%ButterflyKerl(l)%nr*blocks%ButterflyKerl(l)%nc
      enddo
   end subroutine C_BF_Get_Layout

   !>**** The ranges and blocks whose sizes C_BF_Get_Layout reported.  Every
   !> array is filled in the sweep order V, Kerl(1..level_butterfly), U, the
   !> blocks of a level row major (i*nc + j), matching how the caller indexes
   !> them.  blk_ptr is C_NULL_PTR where a local block is absent.
   subroutine C_BF_Get_Blocks(bf_Cptr, lvl_nr, lvl_nc, lvl_idxr, lvl_idxc, lvl_incr, lvl_incc, blk_rows, blk_cols, blk_ptr) bind(c, name="c_bf_get_blocks")
      implicit none
      type(c_ptr), value :: bf_Cptr
      integer :: lvl_nr(*), lvl_nc(*), lvl_idxr(*), lvl_idxc(*), lvl_incr(*), lvl_incc(*)
      integer :: blk_rows(*), blk_cols(*)
      type(c_ptr) :: blk_ptr(*)
      type(matrixblock), pointer :: blocks
      integer :: l, i, j, at, lv

      call c_f_pointer(bf_Cptr, blocks)
      at = 0
      lv = 0

      !>**** V: one row of nblk_loc blocks
      lv = lv + 1
      lvl_nr(lv) = 1; lvl_nc(lv) = blocks%ButterflyV%nblk_loc
      lvl_idxr(lv) = 1; lvl_incr(lv) = 1
      lvl_idxc(lv) = blocks%ButterflyV%idx; lvl_incc(lv) = blocks%ButterflyV%inc
      do j = 1, blocks%ButterflyV%nblk_loc
         at = at + 1
         if (associated(blocks%ButterflyV%blocks(j)%matrix)) then
            blk_rows(at) = size(blocks%ButterflyV%blocks(j)%matrix, 1)
            blk_cols(at) = size(blocks%ButterflyV%blocks(j)%matrix, 2)
            blk_ptr(at) = c_loc(blocks%ButterflyV%blocks(j)%matrix(1, 1))
         else
            blk_rows(at) = 0; blk_cols(at) = 0; blk_ptr(at) = C_NULL_PTR
         endif
      enddo

      !>**** the interior factors
      do l = 1, blocks%level_butterfly
         lv = lv + 1
         lvl_nr(lv) = blocks%ButterflyKerl(l)%nr; lvl_nc(lv) = blocks%ButterflyKerl(l)%nc
         lvl_idxr(lv) = blocks%ButterflyKerl(l)%idx_r; lvl_incr(lv) = blocks%ButterflyKerl(l)%inc_r
         lvl_idxc(lv) = blocks%ButterflyKerl(l)%idx_c; lvl_incc(lv) = blocks%ButterflyKerl(l)%inc_c
         do i = 1, blocks%ButterflyKerl(l)%nr
            do j = 1, blocks%ButterflyKerl(l)%nc
               at = at + 1
               if (associated(blocks%ButterflyKerl(l)%blocks(i, j)%matrix)) then
                  blk_rows(at) = size(blocks%ButterflyKerl(l)%blocks(i, j)%matrix, 1)
                  blk_cols(at) = size(blocks%ButterflyKerl(l)%blocks(i, j)%matrix, 2)
                  blk_ptr(at) = c_loc(blocks%ButterflyKerl(l)%blocks(i, j)%matrix(1, 1))
               else
                  blk_rows(at) = 0; blk_cols(at) = 0; blk_ptr(at) = C_NULL_PTR
               endif
            enddo
         enddo
      enddo

      !>**** U: one column of nblk_loc blocks
      lv = lv + 1
      lvl_nr(lv) = blocks%ButterflyU%nblk_loc; lvl_nc(lv) = 1
      lvl_idxr(lv) = blocks%ButterflyU%idx; lvl_incr(lv) = blocks%ButterflyU%inc
      lvl_idxc(lv) = 1; lvl_incc(lv) = 1
      do i = 1, blocks%ButterflyU%nblk_loc
         at = at + 1
         if (associated(blocks%ButterflyU%blocks(i)%matrix)) then
            blk_rows(at) = size(blocks%ButterflyU%blocks(i)%matrix, 1)
            blk_cols(at) = size(blocks%ButterflyU%blocks(i)%matrix, 2)
            blk_ptr(at) = c_loc(blocks%ButterflyU%blocks(i)%matrix(1, 1))
         else
            blk_rows(at) = 0; blk_cols(at) = 0; blk_ptr(at) = C_NULL_PTR
         endif
      enddo
   end subroutine C_BF_Get_Blocks

   subroutine C_BF_Construct_Init(M, N, M_loc, N_loc, nnsr, nnsc, mshr_Cptr, mshc_Cptr, bf_Cptr, option_Cptr, stats_Cptr, msh_Cptr, ker_Cptr, ptree_Cptr, C_FuncDistmn, C_FuncNearFar, C_QuantApp) bind(c, name="c_bf_construct_init")
      implicit none
      integer M, N

      integer Maxlevel
      integer i, j, k, ii, edge, threads_num, nth, Dimn, nmpi, ninc, acam
      integer, allocatable:: groupmembers(:)
      integer level
      integer M_loc, N_loc
      integer nnsr(*), nnsc(*)
      type(c_ptr) :: bf_Cptr
      type(c_ptr) :: option_Cptr
      type(c_ptr) :: stats_Cptr
      type(c_ptr) :: msh_Cptr, mshr_Cptr, mshc_Cptr
      type(c_ptr) :: ker_Cptr
      type(c_ptr) :: ptree_Cptr

      type(Hoption), pointer::option
      type(Hstat), pointer::stats
      type(mesh), pointer::msh, mshr, mshc
      type(kernelquant), pointer::ker
      type(matrixblock), pointer::blocks
      type(proctree), pointer::ptree
      integer seed_myid(50)
      integer times(8)
      real(kind=8) t1, t2
      character(len=1024)  :: strings
      integer Maxgroup_rc
      integer(kind=8)::idx,kk,knn

      type(c_ptr), intent(in), target :: C_QuantApp
      type(c_funptr), intent(in), value, target :: C_FuncDistmn
      type(c_funptr), intent(in), value, target :: C_FuncNearFar

      !>**** allocate BPACK solver structures
      allocate (blocks)
      allocate (msh)
      allocate (ker)

      call c_f_pointer(option_Cptr, option)
      call c_f_pointer(stats_Cptr, stats)
      call c_f_pointer(ptree_Cptr, ptree)
      call c_f_pointer(mshr_Cptr, mshr)
      call c_f_pointer(mshc_Cptr, mshc)
#ifdef HAVE_MPI
      if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) 'NUMBER_MPI=', ptree%nproc
#endif
      threads_num = 1
      CALL getenv("OMP_NUM_THREADS", strings)
      strings = TRIM(strings)
      if (LEN_TRIM(strings) > 0) then
         read (strings, *) threads_num
      endif
      if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) 'OMP_NUM_THREADS=', threads_num
#ifdef HAVE_OPENMP
      call OMP_set_num_threads(threads_num)
#endif

      !>**** create a random seed
      ! call DATE_AND_TIME(values=times)     ! Get the current time
      ! seed_myid(1) = times(4)*(360000*times(5) + 6000*times(6) + 100*times(7) + times(8))
      ! seed_myid(1) = myid*1000
      ! call RANDOM_SEED(PUT=seed_myid)
      call init_random_seed()

      ! if(ptree%MyID==Main_ID)then
      ! write(*,*) "BPACK_BUTTERFLY_SOLVER"
      ! write(*,*) "   "
      ! endif

      !>**** register the user-defined function and type in ker
      if (option%nogeo == 2) then
         ker%C_QuantApp => C_QuantApp
         ker%C_FuncDistmn => C_FuncDistmn
         ker%C_FuncNearFar => C_FuncNearFar
      endif

      call assert(mshr%Nunk == M, 'mshr%Nunk\=M')
      call assert(mshc%Nunk == N, 'mshc%Nunk\=N')
      Maxgroup_rc = min(mshc%Maxgroup, mshr%Maxgroup)
      ! call assert(mshc%Maxgroup==mshr%Maxgroup,'mshc%Maxgroup\=mshr%Maxgroup')

      msh%Nunk = N + M
      msh%Maxgroup = Maxgroup_rc*2 + 1
      allocate (msh%basis_group(msh%Maxgroup))
      msh%basis_group(1)%head = 1
      msh%basis_group(1)%tail = N + M
      call copy_basis_group(mshr%basis_group, 1, Maxgroup_rc, msh%basis_group, 2, msh%Maxgroup, 0)
      call copy_basis_group(mshc%basis_group, 1, Maxgroup_rc, msh%basis_group, 3, msh%Maxgroup, mshr%Nunk)
      ! msh%new2old maps the indices in a larger (M+N)x(M+N) matrix into the MxM and NxN matrices
      allocate (msh%new2old(msh%Nunk))
      do ii = 1, M
         msh%new2old(ii) = ii
      enddo
      do ii = 1 + M, N + M
         msh%new2old(ii) = -(ii - M)
      enddo
      !>**** generate msh%xyz(1:Dimn,-N:M), needed in KNN
      if (option%nogeo ==0 .or. option%nogeo ==4) then
         Dimn = size(mshr%xyz,1)
         allocate(msh%xyz(1:Dimn,-N:M))
         msh%xyz=0
         do ii=1,M
            msh%xyz(1:Dimn,ii) = mshr%xyz(1:Dimn,mshr%new2old(ii))
         enddo
         do ii=1,N
            msh%xyz(:,-ii) = mshc%xyz(:,mshc%new2old(ii))
         enddo
      endif

      !>**** construct a list of k-nearest neighbours for each point
      if (option%nogeo /= 3 .and. option%nogeo /= 4 .and. option%knn > 0) then
         call FindKNNs(option, msh, ker, stats, ptree, 2, 3)
      endif

      if ((option%nogeo == 3 .or. option%nogeo == 4) .and. option%knn > 0) then
         allocate (msh%nns(msh%Nunk, option%knn))
         do ii = 1, M
         do kk = 1, option%knn
            knn = option%knn
            idx=kk + (ii - 1)*knn
            if (nnsr(idx) /= 0) then
               msh%nns(ii, kk) = nnsr(idx) + M
            else
               msh%nns(ii, kk) = 0
            endif
         enddo
         enddo
         do ii = 1, N
         do kk = 1, option%knn
            knn = option%knn
            idx=kk + (ii - 1)*knn
            msh%nns(ii + M, kk) = nnsc(idx)
         enddo
         enddo
      endif

      blocks%level = 1
      blocks%col_group = 3
      blocks%row_group = 2
      blocks%pgno = 1
      blocks%headm = msh%basis_group(blocks%row_group)%head
      blocks%headn = msh%basis_group(blocks%col_group)%head
      blocks%M = M
      blocks%N = N
      blocks%style = 2

      Maxlevel = GetTreelevel(msh%Maxgroup) - 1

      if (blocks%level > option%LRlevel) then
         blocks%level_butterfly = 0 ! low rank below LRlevel
      else
         blocks%level_butterfly = Maxlevel - blocks%level   ! butterfly
      endif

      call ComputeParallelIndices(blocks, blocks%pgno, ptree, msh)

      M_loc = blocks%M_loc
      N_loc = blocks%N_loc

      !>**** return the C address of BPACK structures to C caller
      bf_Cptr = c_loc(blocks)
      option_Cptr = c_loc(option)
      stats_Cptr = c_loc(stats)
      msh_Cptr = c_loc(msh)
      ker_Cptr = c_loc(ker)
      ptree_Cptr = c_loc(ptree)

   end subroutine C_BF_Construct_Init

!>**** C interface of BF construction via blackbox matvec
   !> @param bf_Cptr: the structure containing the block (inout)
   !> @param option_Cptr: the structure containing option (in)
   !> @param stats_Cptr: the structure containing statistics (inout)
   !> @param msh_Cptr: the structure containing points and ordering information (in)
   !> @param ker_Cptr: the structure containing kernel quantities (inout)
   !> @param ptree_Cptr: the structure containing process tree (in)
   !> @param C_FuncBMatVec: the C_pointer to user-provided function to multiply A and A* with vectors (in)
   !> @param C_QuantApp: the C_pointer to user-defined quantities required to for entry evaluation,sampling,distance and compressibility test (in)
   subroutine C_BF_Construct_Matvec_Compute(bf_Cptr, option_Cptr, stats_Cptr, msh_Cptr, ker_Cptr, ptree_Cptr, C_FuncBMatVec, C_QuantApp) bind(c, name="c_bf_construct_matvec_compute")
      implicit none

      integer Maxlevel
      integer i, j, k, ii, edge, threads_num, nth, Dimn, nmpi, ninc, acam
      integer, allocatable:: groupmembers(:)
      integer level
      type(c_ptr) :: bf_Cptr
      type(c_ptr) :: option_Cptr
      type(c_ptr) :: stats_Cptr
      type(c_ptr) :: msh_Cptr
      type(c_ptr) :: ker_Cptr
      type(c_ptr) :: ptree_Cptr
      type(c_ptr), intent(in), target :: C_QuantApp
      type(c_funptr), intent(in), value, target :: C_FuncBMatVec

      type(Hoption), pointer::option
      type(Hstat), pointer::stats
      type(mesh), pointer::msh
      type(kernelquant), pointer::ker
      type(matrixblock), pointer::blocks
      type(proctree), pointer::ptree
      integer seed_myid(50)
      integer times(8)
      real(kind=8) t1, t2, error
      integer ierr, gpu_info

      !>**** allocate BPACK solver structures

      call c_f_pointer(option_Cptr, option)
      call c_f_pointer(stats_Cptr, stats)
      call c_f_pointer(ptree_Cptr, ptree)
      call c_f_pointer(msh_Cptr, msh)
      call c_f_pointer(bf_Cptr, blocks)
      call c_f_pointer(ker_Cptr, ker)
      if (allocated(msh%xyz)) deallocate (msh%xyz)

      if (.not. allocated(stats%rankmax_of_level)) allocate (stats%rankmax_of_level(0:0))
      stats%rankmax_of_level(0) = 0
      if (.not. allocated(stats%rankmax_of_level_global)) allocate (stats%rankmax_of_level_global(0:0))
      stats%rankmax_of_level_global(0) = 0

      ! !>**** register the user-defined function and type in ker
      ker%C_QuantApp => C_QuantApp
      ker%C_FuncBMatVec => C_FuncBMatVec

      t1 = MPI_Wtime()
      if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) " "
      if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) "FastMATVEC-based BF construction......"

      gpu_info = 1
      if (BF_gpu_sketch_ok(blocks, option, ptree)) &
         call BF_randomized_gpu(blocks, C_FuncBMatVec, c_loc(C_QuantApp), error, option, stats, ptree, msh, gpu_info)
      if (gpu_info /= 0) &
         call BF_randomized(blocks%pgno, blocks%level_butterfly, option%rank0, option%rankrate, blocks, ker, Bmatvec_user_C, error, 'CMatVec', option, stats, ptree, msh)

      call BF_ComputeMemory(blocks, stats%Mem_Comp_for)

      if (option%verbosity >= 2)call BF_print_size(blocks)

      t2 = MPI_Wtime()

      if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) "FastMATVEC-based BF construction finished in", t2-t1, 'Seconds with', stats%Mem_Comp_for,'MB Memory'




      stats%rankmax_of_level(0) = blocks%rankmax
      stats%rankmax_of_level_global(0) = stats%rankmax_of_level(0)
      stats%Mem_Fill = stats%Mem_Comp_for + stats%Mem_Direct_for
      call LogMemory(stats, stats%Mem_Fill)
      stats%Time_Fill = stats%Time_Fill + t2 - t1
      stats%Flop_Fill = stats%Flop_Fill + stats%Flop_Tmp
      !>**** return the C address of BPACK structures to C caller
      bf_Cptr = c_loc(blocks)
      option_Cptr = c_loc(option)
      stats_Cptr = c_loc(stats)
      msh_Cptr = c_loc(msh)
      ker_Cptr = c_loc(ker)
      ptree_Cptr = c_loc(ptree)


      ! if (ptree%MyID == Main_ID ) then
      !    write (*, *) 'time_tmp', time_tmp, 'randomized_bf time,', t2-t1, 'stats%Time_random,', stats%Time_random, 'mem', stats%Mem_Comp_for
      ! endif


   end subroutine C_BF_Construct_Matvec_Compute

!>**** C interface of a low-rank term added to every entry the next constructions of a matrix take
   !> (c_bpack_construct_element_compute): its entries become A(i, j) + S(i, j), S the low-rank block bf on the
   !> matrix's rows and columns and with its row layout (a c_bf_* block, e.g. from c_bf_schur_deterministic).
   !> Each rank keeps its own rows of S's factors; the rows another rank needs come from their owners when it
   !> needs them (BPACK_addend_fetch).  The GPU HODLR construction adds S on the device, the CPU constructions
   !> when they take the entries (element_Zmn_blocklist_user).  Until c_bpack_clear_entry_addend
   !> @param ker_Cptr: the structure containing kernel quantities of the matrix (inout)
   !> @param bf_Cptr: the low-rank block S (in)
   !> @param ptree_Cptr: the structure containing process tree of S (in)
   subroutine C_BPACK_Set_Entry_Addend(ker_Cptr, bf_Cptr, ptree_Cptr) bind(c, name="c_bpack_set_entry_addend")
      implicit none
      type(c_ptr) :: ker_Cptr, bf_Cptr, ptree_Cptr
      type(kernelquant), pointer::ker
      type(matrixblock), pointer::blocks
      type(proctree), pointer::ptree
      integer r, me, i, mloc, nloc

      call c_f_pointer(ker_Cptr, ker)
      call c_f_pointer(bf_Cptr, blocks)
      call c_f_pointer(ptree_Cptr, ptree)
      call BPACK_require(blocks%level_butterfly == 0, 'c_bpack_set_entry_addend: the block must be low rank')
      if (allocated(ker%addend)) deallocate (ker%addend)
      allocate (ker%addend)
      r = size(blocks%ButterflyU%blocks(1)%matrix, 2)
      ker%addend%r = r
      ker%addend%head = ptree%pgrp(blocks%pgno)%head
      ker%addend%mp = blocks%M_p
      ker%addend%np = blocks%N_p
      me = ptree%MyID - ker%addend%head + 1
      mloc = blocks%M_loc
      nloc = blocks%N_loc
      allocate (ker%addend%u(max(mloc, 1), r), ker%addend%v(max(nloc, 1), r))
      allocate (ker%addend%urow(max(mloc, 1)), ker%addend%vrow(max(nloc, 1)))
      allocate (ker%addend%umap(blocks%M), ker%addend%vmap(blocks%N))
      ker%addend%umap = 0
      ker%addend%vmap = 0
      if (mloc > 0) ker%addend%u(1:mloc, :) = blocks%ButterflyU%blocks(1)%matrix(1:mloc, 1:r)
      if (nloc > 0) ker%addend%v(1:nloc, :) = blocks%ButterflyV%blocks(1)%matrix(1:nloc, 1:r)
      do i = 1, mloc
         ker%addend%urow(i) = blocks%M_p(me, 1) + i - 1
         ker%addend%umap(ker%addend%urow(i)) = i
      enddo
      do i = 1, nloc
         ker%addend%vrow(i) = blocks%N_p(me, 1) + i - 1
         ker%addend%vmap(ker%addend%vrow(i)) = i
      enddo
      ker%addend%nu = mloc
      ker%addend%nu_loc = mloc
      ker%addend%nv = nloc
      ker%addend%nv_loc = nloc
   end subroutine C_BPACK_Set_Entry_Addend

   !> C interface: the matrix's low-rank entry term (c_bpack_set_entry_addend) removed
   !> @param ker_Cptr: the structure containing kernel quantities of the matrix (inout)
   subroutine C_BPACK_Clear_Entry_Addend(ker_Cptr) bind(c, name="c_bpack_clear_entry_addend")
      implicit none
      type(c_ptr) :: ker_Cptr
      type(kernelquant), pointer::ker

      call c_f_pointer(ker_Cptr, ker)
      if (allocated(ker%addend)) deallocate (ker%addend)
   end subroutine C_BPACK_Clear_Entry_Addend

!>**** C interface of the Schur update S = -F21*inv(F11)*F12 of a sparse front, computed from the
   !> factors of low-rank F21 = U21*V21^T and F12 = U12*V12^T (butterflies are not supported yet):
   !> S = -U21*(V21^T*inv(F11)*U12)*V12^T, one solve with F11 on the rank(F12) columns of U12 (on the
   !> GPU for a GPU HODLR) instead of the randomized sampling of C_BF_Construct_Matvec_Compute, then a
   !> recompression to option%tol_rand of S: for a GPU HODLR F11 on the GPUs of its state, by TSQRs
   !> (BF_gpu_schur_recompress), else on the CPU. The blocks are stored unscaled (scale_factor 1).
   !> @param bf21_Cptr: the block F21, its rows S's rows and its columns F11's rows (in)
   !> @param bf12_Cptr: the block F12, its rows F11's rows and its columns S's columns (in)
   !> @param bmat11_Cptr: the factored F11 (in)
   !> @param option11_Cptr: the structure containing option of F11 (in)
   !> @param stats11_Cptr: the structure containing statistics of F11, the solve counted as by C_BPACK_Inv_Mult (inout)
   !> @param ptree11_Cptr: the structure containing process tree of F11 (in)
   !> @param bfS_Cptr: the block S from C_BF_Construct_Init (inout)
   !> @param optionS_Cptr: the structure containing option of S (in)
   !> @param statsS_Cptr: the structure containing statistics of S (inout)
   !> @param ptreeS_Cptr: the structure containing process tree of S (in)
   subroutine C_BF_Schur_Deterministic(bf21_Cptr, bf12_Cptr, bmat11_Cptr, option11_Cptr, stats11_Cptr, ptree11_Cptr, bfS_Cptr, optionS_Cptr, statsS_Cptr, ptreeS_Cptr) bind(c, name="c_bf_schur_deterministic")
      implicit none
      type(c_ptr) :: bf21_Cptr, bf12_Cptr, bmat11_Cptr, option11_Cptr, stats11_Cptr, ptree11_Cptr
      type(c_ptr) :: bfS_Cptr, optionS_Cptr, statsS_Cptr, ptreeS_Cptr

      type(matrixblock), pointer::blocks21, blocks12, blocks
      type(Bmatrix), pointer::bmat11
      type(Hoption), pointer::option, option11
      type(Hstat), pointer::stats
      type(proctree), pointer::ptree
      character(kind=c_char, len=1) :: transN(1)
      integer n11, M_loc, N_loc, r12, r21, r0, ku, kv, mn, rank, i, comm, ierr
      DT, allocatable::W(:, :), Cmat(:, :), U0(:, :), V0(:, :), QU(:, :), QV(:, :), RU(:, :), RV(:, :), core(:, :), UU(:, :), VV(:, :)
      DTR, allocatable::Singular(:)
      real(kind=8) t1, t2, flop, flops

      call c_f_pointer(bf21_Cptr, blocks21)
      call c_f_pointer(bf12_Cptr, blocks12)
      call c_f_pointer(bfS_Cptr, blocks)
      call c_f_pointer(optionS_Cptr, option)
      call c_f_pointer(statsS_Cptr, stats)
      call c_f_pointer(ptreeS_Cptr, ptree)

      call BPACK_require(blocks21%level_butterfly == 0 .and. blocks12%level_butterfly == 0 .and. blocks%level_butterfly == 0, &
                         'c_bf_schur_deterministic: F21, F12 and S must be low-rank blocks (butterflies are not supported yet)')
      call BPACK_require(blocks12%M_loc == blocks21%N_loc .and. blocks21%M_loc == blocks%M_loc .and. blocks12%N_loc == blocks%N_loc, &
                         'c_bf_schur_deterministic: the local rows and columns of F21, F12 and S do not match')

      t1 = MPI_Wtime()
      flops = 0
      comm = ptree%pgrp(blocks%pgno)%Comm
      n11 = blocks12%M_loc
      M_loc = blocks%M_loc
      N_loc = blocks%N_loc
      r12 = size(blocks12%ButterflyU%blocks(1)%matrix, 2)
      r21 = size(blocks21%ButterflyU%blocks(1)%matrix, 2)

      !>**** W = inv(F11)*U12, then Cmat = V21^T*W
      allocate (W(n11, r12))
      transN(1) = 'N'
      call C_BPACK_Inv_Mult(transN, blocks12%ButterflyU%blocks(1)%matrix, W, n11, n11, r12, bmat11_Cptr, option11_Cptr, stats11_Cptr, ptree11_Cptr)
      allocate (Cmat(r21, r12))
      Cmat = 0
      if (n11 > 0) then
         call gemmf90(blocks21%ButterflyV%blocks(1)%matrix, n11, W, n11, Cmat, r21, 'T', 'N', r21, r12, n11, BPACK_cone, BPACK_czero, flop=flop)
         flops = flops + flop
      endif
      call MPI_ALLREDUCE(MPI_IN_PLACE, Cmat, r21*r12, MPI_DT, MPI_SUM, comm, ierr)
      deallocate (W)

      call c_f_pointer(bmat11_Cptr, bmat11)
      call c_f_pointer(option11_Cptr, option11)
      if (c_associated(bmat11%gpu) .and. option11%HODLR_use_gpu > 0) then
         !>**** F11 on the GPU: the recompression of S on the GPUs (TSQRs of U0 and of V0 times its R)
         call BF_gpu_schur_recompress(bmat11%gpu, blocks21, blocks12, Cmat, blocks, option, ptree, rank, flop)
         flops = flops + flop
         deallocate (Cmat)
      else
         !>**** S = U0*V0^T, through the smaller of rank(F12) and rank(F21)
         r0 = min(r12, r21)
         allocate (U0(M_loc, r0), V0(N_loc, r0))
         if (r12 <= r21) then
            if (M_loc > 0) then
               call gemmf90(blocks21%ButterflyU%blocks(1)%matrix, M_loc, Cmat, r21, U0, M_loc, 'N', 'N', M_loc, r12, r21, -BPACK_cone, BPACK_czero, flop=flop)
               flops = flops + flop
            endif
            V0 = blocks12%ButterflyV%blocks(1)%matrix
         else
            U0 = -blocks21%ButterflyU%blocks(1)%matrix
            if (N_loc > 0) then
               call gemmf90(blocks12%ButterflyV%blocks(1)%matrix, N_loc, Cmat, r21, V0, N_loc, 'N', 'T', N_loc, r21, r12, BPACK_cone, BPACK_czero, flop=flop)
               flops = flops + flop
            endif
         endif
         deallocate (Cmat)

         !>**** recompression: U0 = QU*RU and V0 = QV*RV with orthonormal QU and QV, then the SVD of RU*RV^T
         allocate (QU(M_loc, r0), QV(N_loc, r0))
         QU = U0
         call PComputeRange(blocks%M_p, r0, QU, ku, BPACK_SafeEps, ptree, blocks%pgno, Flops=flop)
         flops = flops + flop
         QV = V0
         call PComputeRange(blocks%N_p, r0, QV, kv, BPACK_SafeEps, ptree, blocks%pgno, Flops=flop)
         flops = flops + flop
         allocate (RU(ku, r0), RV(kv, r0))
         RU = 0
         RV = 0
         if (M_loc > 0) then
            call gemmf90(QU, M_loc, U0, M_loc, RU, ku, 'C', 'N', ku, r0, M_loc, BPACK_cone, BPACK_czero, flop=flop)
            flops = flops + flop
         endif
         if (N_loc > 0) then
            call gemmf90(QV, N_loc, V0, N_loc, RV, kv, 'C', 'N', kv, r0, N_loc, BPACK_cone, BPACK_czero, flop=flop)
            flops = flops + flop
         endif
         call MPI_ALLREDUCE(MPI_IN_PLACE, RU, ku*r0, MPI_DT, MPI_SUM, comm, ierr)
         call MPI_ALLREDUCE(MPI_IN_PLACE, RV, kv*r0, MPI_DT, MPI_SUM, comm, ierr)
         deallocate (U0, V0)
         allocate (core(ku, kv))
         call gemmf90(RU, ku, RV, kv, core, ku, 'N', 'T', ku, kv, r0, BPACK_cone, BPACK_czero, flop=flop)
         flops = flops + flop
         deallocate (RU, RV)

         ! the truncation on one rank, so that every rank keeps the same rank
         mn = min(ku, kv)
         allocate (UU(ku, mn), VV(mn, kv), Singular(mn))
         if (ptree%MyID == ptree%pgrp(blocks%pgno)%head) then
            call SVD_Truncate(core, ku, kv, mn, UU, VV, Singular, option%tol_rand, BPACK_SafeUnderflow, rank, flop=flop)
            flops = flops + flop
         endif
         call MPI_Bcast(rank, 1, MPI_INTEGER, 0, comm, ierr)
         call MPI_Bcast(UU, ku*mn, MPI_DT, 0, comm, ierr)
         call MPI_Bcast(VV, mn*kv, MPI_DT, 0, comm, ierr)
         call MPI_Bcast(Singular, mn, MPI_DTR, 0, comm, ierr)
         deallocate (core)
         do i = 1, rank
            UU(:, i) = UU(:, i)*Singular(i)
         enddo

         !>**** S = (QU*UU*Sigma)*(QV*VV^T)^T
         call BF_lr_factors_alloc(blocks, rank, option)
         if (M_loc > 0) then
            call gemmf90(QU, M_loc, UU, ku, blocks%ButterflyU%blocks(1)%matrix, M_loc, 'N', 'N', M_loc, rank, ku, BPACK_cone, BPACK_czero, flop=flop)
            flops = flops + flop
         endif
         if (N_loc > 0) then
            call gemmf90(QV, N_loc, VV, mn, blocks%ButterflyV%blocks(1)%matrix, N_loc, 'N', 'T', N_loc, rank, kv, BPACK_cone, BPACK_czero, flop=flop)
            flops = flops + flop
         endif
         deallocate (QU, QV, UU, VV, Singular)
      endif

      t2 = MPI_Wtime()
      if (.not. allocated(stats%rankmax_of_level)) allocate (stats%rankmax_of_level(0:0))
      if (.not. allocated(stats%rankmax_of_level_global)) allocate (stats%rankmax_of_level_global(0:0))
      stats%rankmax_of_level(0) = blocks%rankmax
      stats%rankmax_of_level_global(0) = stats%rankmax_of_level(0)
      call BF_ComputeMemory(blocks, stats%Mem_Comp_for)
      stats%Mem_Fill = stats%Mem_Comp_for + stats%Mem_Direct_for
      call LogMemory(stats, stats%Mem_Fill)
      stats%Time_Fill = stats%Time_Fill + t2 - t1
      stats%Flop_Fill = stats%Flop_Fill + flops
      if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) "Deterministic Schur update of rank", rank, "from ranks", r21, r12, "in", t2 - t1, 'Seconds'

   end subroutine C_BF_Schur_Deterministic

!>**** C interface of BF construction via entry extraction
   !> @param bf_Cptr: the structure containing the block (inout)
   !> @param option_Cptr: the structure containing option (in)
   !> @param stats_Cptr: the structure containing statistics (inout)
   !> @param msh_Cptr: the structure containing points and ordering information (in)
   !> @param ker_Cptr: the structure containing kernel quantities (inout)
   !> @param ptree_Cptr: the structure containing process tree (in)
   !> @param C_FuncZmn: the C_pointer to user-provided function to sample mn^th entry of a block (in)
   !> @param C_FuncZmnBlock: the C_pointer to user-provided function to extract a list of intersections from a block (in)
   !> @param C_QuantApp: the C_pointer to user-defined quantities required to for entry evaluation,sampling,distance and compressibility test (in)
   subroutine C_BF_Construct_Element_Compute(bf_Cptr, option_Cptr, stats_Cptr, msh_Cptr, ker_Cptr, ptree_Cptr, C_FuncZmn, C_FuncZmnBlock, C_QuantApp) bind(c, name="c_bf_construct_element_compute")
      implicit none

      integer Maxlevel
      integer i, j, k, ii, edge, threads_num, nth, Dimn, nmpi, ninc, acam
      integer, allocatable:: groupmembers(:)
      integer level
      type(c_ptr) :: bf_Cptr
      type(c_ptr) :: option_Cptr
      type(c_ptr) :: stats_Cptr
      type(c_ptr) :: msh_Cptr
      type(c_ptr) :: ker_Cptr
      type(c_ptr) :: ptree_Cptr
      type(c_ptr), intent(in), target :: C_QuantApp
      type(c_funptr), intent(in), value, target :: C_FuncZmn
      type(c_funptr), intent(in), value, target :: C_FuncZmnBlock

      type(Hoption), pointer::option
      type(Hstat), pointer::stats
      type(mesh), pointer::msh
      type(kernelquant), pointer::ker
      type(matrixblock), pointer::blocks
      type(proctree), pointer::ptree
      integer seed_myid(50)
      integer times(8)
      real(kind=8) t1, t2, error, Memory, tol_comp_tmp
      integer ierr,pp,knn_tmp
      integer:: boundary_map(1,1)
      integer groupm_start, Nboundall,Ninadmissible
      integer(c_int) :: gpu_dim
      real(c_double) :: gpu_warm

      !>**** allocate BPACK solver structures

      call c_f_pointer(option_Cptr, option)
      call c_f_pointer(stats_Cptr, stats)
      call c_f_pointer(ptree_Cptr, ptree)
      call c_f_pointer(msh_Cptr, msh)
      call c_f_pointer(bf_Cptr, blocks)
      call c_f_pointer(ker_Cptr, ker)
      !>**** a GPU evaluator registered for the butterfly (c_bf_set_gpu_*)
      !> gives its entries on the device: bound here, while the mesh still has
      !> its points, and warmed up outside the construction's time.  Either
      !> option asks for the GPU, as for BF_gpu_rankreveal_ok: a STRUMPACK H2
      !> front's F12 and F21 carry H2_use_gpu and HODLR_use_gpu 0.
      ker%gpu_entries = c_null_ptr
      gpu_warm = 0
      if ((option%HODLR_use_gpu > 0 .or. option%H2_use_gpu > 0) .and. BPACK_gpu_available()) then
         if (allocated(msh%xyz)) then
            gpu_dim = size(msh%xyz, 1)
            call c_bf_gpu_entries(bf_Cptr, blocks%M, blocks%N, gpu_dim, c_loc(msh%xyz(1, lbound(msh%xyz, 2))), &
                                  ker%gpu_entries, gpu_warm)
         else
            gpu_dim = 0
            call c_bf_gpu_entries(bf_Cptr, blocks%M, blocks%N, gpu_dim, c_null_ptr, ker%gpu_entries, gpu_warm)
         endif
         stats%Time_GPU_Warmup = stats%Time_GPU_Warmup + gpu_warm
         if (c_associated(ker%gpu_entries) .and. ptree%MyID == Main_ID .and. option%verbosity >= 0) &
            write (*, *) 'the entries from the GPU evaluator, its warm-up', gpu_warm, 'Seconds (not in the time below)'
      endif
      if (allocated(msh%xyz)) deallocate (msh%xyz)
      ! !>**** register the user-defined function and type in ker
      ker%C_QuantApp => C_QuantApp
      ker%C_FuncZmnBlock => C_FuncZmnBlock
      ker%C_FuncZmn => C_FuncZmn

      t1 = MPI_Wtime()
      if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) " "
      if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) "EntryExtraction-based BF construction......"

      groupm_start = 0
      Nboundall = 0
      Ninadmissible = 0
      if (option%forwardN15flag == 1) then
         knn_tmp = option%knn
         option%knn=0
         call BF_compress_N15(blocks, boundary_map, Nboundall, Ninadmissible, groupm_start, option, Memory, stats, msh, ker, ptree, 1)
         option%knn=knn_tmp
         call BF_sym2asym(blocks)
      elseif (option%forwardN15flag == 2) then
         call BF_compress_NlogN(blocks, boundary_map, Nboundall, Ninadmissible, groupm_start, option, Memory, stats, msh, ker, ptree, 1)
         call BF_checkError(blocks, option, msh, ker, stats, ptree, 0, -1, error)
         if(error>50*option%tol_comp)then
            pp = ptree%myid - ptree%pgrp(blocks%pgno)%head + 1
            if(option%verbosity>=0 .and. pp==1)write(*,*)'warning: error ',error,',  with the N15 algorithm'
            call BF_delete(blocks,0)
            knn_tmp = option%knn
            option%tol_comp=option%tol_comp*5
            option%knn=0
            call BF_compress_N15(blocks, boundary_map, Nboundall, Ninadmissible, groupm_start, option, Memory, stats, msh, ker, ptree, 1)
            option%knn=knn_tmp
            option%tol_comp=option%tol_comp/5
            call BF_sym2asym(blocks)
         endif
      elseif (BF_gpu_construct_ok(blocks, option)) then
         call BF_gpu_construct(blocks, option, stats, msh, ker, ptree)
         call BF_ComputeMemory(blocks, Memory)
      else
         call BF_compress_NlogN(blocks, boundary_map, Nboundall, Ninadmissible, groupm_start, option, Memory, stats, msh, ker, ptree, 1)
      end if

      if (option%verbosity >= 0) call BF_checkError(blocks, option, msh, ker, stats, ptree, 0, option%verbosity)
      call BF_ComputeMemory(blocks, stats%Mem_Comp_for)

      if (option%verbosity >= 2)call BF_print_size(blocks)

      !>**** delete neighours in msh
      if(allocated(msh%nns))then
         call LogMemory(stats, -SIZEOF(msh%nns)/1024.0d3)
         deallocate(msh%nns)
      endif

      t2 = MPI_Wtime()

      if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) "EntryExtraction-based BF construction finished in", t2-t1, 'Seconds with', Memory,'MB Memory'

      if (.not. allocated(stats%rankmax_of_level)) allocate (stats%rankmax_of_level(0:0))
      if (.not. allocated(stats%rankmax_of_level_global)) allocate (stats%rankmax_of_level_global(0:0))
      stats%rankmax_of_level(0) = blocks%rankmax
      stats%rankmax_of_level_global(0) = stats%rankmax_of_level(0)
      stats%Mem_Fill = stats%Mem_Comp_for + stats%Mem_Direct_for
      call LogMemory(stats, stats%Mem_Fill)
      stats%Time_Fill = stats%Time_Fill + t2 - t1
      ! stats%Flop_Fill = stats%Flop_Fill + stats%Flop_Tmp ! Flop_Fill already counted in BF_compress_NlogN
      ker%gpu_entries = c_null_ptr  ! (bound for this construction only)
      !>**** return the C address of BPACK structures to C caller
      bf_Cptr = c_loc(blocks)
      option_Cptr = c_loc(option)
      stats_Cptr = c_loc(stats)
      msh_Cptr = c_loc(msh)
      ker_Cptr = c_loc(ker)
      ptree_Cptr = c_loc(ptree)

   end subroutine C_BF_Construct_Element_Compute

!>**** C interface of BPACK factorization
   !> @param bmat_Cptr: the structure containing BPACK
   !> @param option_Cptr: the structure containing option
   !> @param stats_Cptr: the structure containing statistics
   !> @param ptree_Cptr: the structure containing process tree
   !> @param msh_Cptr: the structure containing points and ordering information (in)
   subroutine C_BPACK_Factor(bmat_Cptr, option_Cptr, stats_Cptr, ptree_Cptr, msh_Cptr) bind(c, name="c_bpack_factor_fortran")
      implicit none

      type(c_ptr), intent(inout) :: bmat_Cptr
      type(c_ptr), intent(in) :: ptree_Cptr
      type(c_ptr), intent(in) :: msh_Cptr
      type(c_ptr) :: option_Cptr
      type(c_ptr), intent(inout) :: stats_Cptr

      type(Hoption), pointer::option
      type(Hstat), pointer::stats
      type(Bmatrix), pointer::bmat
      type(proctree), pointer::ptree
      type(mesh), pointer::msh

      ! real(kind=8):: tol_fact

      call c_f_pointer(bmat_Cptr, bmat)
      call c_f_pointer(option_Cptr, option)
      call c_f_pointer(stats_Cptr, stats)
      call c_f_pointer(ptree_Cptr, ptree)
      call c_f_pointer(msh_Cptr, msh)

      stats%Flop_Factor = 0
      stats%Time_Factor = 0

      call BPACK_Factorization(bmat, option, stats, ptree, msh)

      ! return the C address of BPACK structures to C caller
      bmat_Cptr = c_loc(bmat)

   end subroutine C_BPACK_Factor

!>**** C interface of BPACK solve
   !> @param x: local solution vector
   !> @param b: local RHS
   !> @param Nloc: size of local RHS
   !> @param Nrhs: number of RHSs
   !> @param bmat_Cptr: the structure containing BPACK
   !> @param option_Cptr: the structure containing option
   !> @param stats_Cptr: the structure containing statistics
   !> @param ptree_Cptr: the structure containing process tree
   subroutine C_BPACK_Solve(x, b, Nloc, Nrhs, bmat_Cptr, option_Cptr, stats_Cptr, ptree_Cptr) bind(c, name="c_bpack_solve_fortran")
      implicit none

      integer Nloc, Nrhs
      DT::x(Nloc, Nrhs), b(Nloc, Nrhs)
      real(kind=8)::tmpnorm,vtmp
      integer ierr

      type(c_ptr), intent(in) :: bmat_Cptr
      type(c_ptr), intent(in) :: ptree_Cptr
      type(c_ptr), intent(in) :: option_Cptr
      type(c_ptr), intent(in) :: stats_Cptr

      type(Hoption), pointer::option
      type(Hstat), pointer::stats
      type(Bmatrix), pointer::bmat

      type(proctree), pointer::ptree

      call c_f_pointer(bmat_Cptr, bmat)

      call c_f_pointer(option_Cptr, option)
      call c_f_pointer(stats_Cptr, stats)
      call c_f_pointer(ptree_Cptr, ptree)

      stats%Flop_Sol = 0
      stats%Time_Sol = 0

      if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) "Solve ......"

      if(option%verbosity >=2)then
         tmpnorm = (fnorm(b,Nloc,Nrhs))**2d0
         vtmp = tmpnorm
         call MPI_ALLREDUCE(vtmp, tmpnorm, 1, MPI_DOUBLE_PRECISION, MPI_SUM, ptree%Comm, ierr)
         if(ptree%MyID==0)write(*,*)'norm B',tmpnorm
      endif

      if (option%ErrSol == 1) then
         call BPACK_Test_Solve_error(bmat, Nloc, option, ptree, stats)
      endif

      call BPACK_Solution(bmat, x, b, Nloc, Nrhs, option, ptree, stats)

      if(option%verbosity >=2)then
         tmpnorm = (fnorm(x,Nloc,Nrhs))**2d0
         vtmp = tmpnorm
         call MPI_ALLREDUCE(vtmp, tmpnorm, 1, MPI_DOUBLE_PRECISION, MPI_SUM, ptree%Comm, ierr)
         if(ptree%MyID==0)write(*,*)'norm X',tmpnorm
      endif

      if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) "Solve finished"
      if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) "    "

   end subroutine C_BPACK_Solve


!>**** C interface of H-tensor solve
   !> @param Ndim: dimensionality
   !> @param x: local solution vector
   !> @param b: local RHS
   !> @param Nloc: size of local RHS
   !> @param Nrhs: number of RHSs
   !> @param bmat_Cptr: the structure containing H-tensor
   !> @param option_Cptr: the structure containing option
   !> @param stats_Cptr: the structure containing statistics
   !> @param ptree_Cptr: the structure containing process tree
   !> @param msh_Cptr: the structure containing points and ordering information
   subroutine C_BPACK_MD_Solve(Ndim, x, b, Nloc, Nrhs, bmat_Cptr, option_Cptr, stats_Cptr, ptree_Cptr, msh_Cptr) bind(c, name="c_bpack_md_solve")
      implicit none
      integer Ndim
      integer Nloc(Ndim), Nrhs
      DT::x(product(Nloc), Nrhs), b(product(Nloc), Nrhs)

      real(kind=8)::tmpnorm,vtmp
      integer ierr

      type(c_ptr), intent(in) :: bmat_Cptr
      type(c_ptr), intent(in) :: ptree_Cptr
      type(c_ptr), intent(in) :: option_Cptr
      type(c_ptr), intent(in) :: stats_Cptr
      type(c_ptr), intent(in) :: msh_Cptr

      type(Hoption), pointer::option
      type(Hstat), pointer::stats
      type(Bmatrix), pointer::bmat
      type(mesh), pointer::msh(:)

      type(proctree), pointer::ptree

      call c_f_pointer(bmat_Cptr, bmat)

      call c_f_pointer(option_Cptr, option)
      call c_f_pointer(stats_Cptr, stats)
      call c_f_pointer(ptree_Cptr, ptree)
      call c_f_pointer(msh_Cptr, msh, [Ndim])

      stats%Flop_Sol = 0
      stats%Time_Sol = 0

      if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) "Solve ......"

      if (option%ErrSol == 1) then
         ! call BPACK_Test_Solve_error(bmat, Nloc, option, ptree, stats)
         write(*,*)'not yet implemented BPACK_MD_Test_Solve_error'
      endif
      if(option%verbosity >=2)then
         tmpnorm = (fnorm(b,product(Nloc),Nrhs))**2d0
         vtmp=tmpnorm
         call MPI_ALLREDUCE(vtmp, tmpnorm, 1, MPI_DOUBLE_PRECISION, MPI_SUM, ptree%Comm, ierr)
         if(ptree%MyID==0)write(*,*)'norm B',tmpnorm
      endif

      call BPACK_MD_Solution(Ndim,bmat, x, b, Nloc, Nrhs, option, ptree, stats,msh)

      if(option%verbosity >=2)then
         tmpnorm = (fnorm(x,product(Nloc),Nrhs))**2d0
         vtmp = tmpnorm
         call MPI_ALLREDUCE(vtmp, tmpnorm, 1, MPI_DOUBLE_PRECISION, MPI_SUM, ptree%Comm, ierr)
         if(ptree%MyID==0)write(*,*)'norm X',tmpnorm
      endif

      if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) "Solve finished"
      if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) "    "

   end subroutine C_BPACK_MD_Solve




!>**** C interface for getting the starting indices (w.r.t. msh(dim_i)%idxs) of each local middle-level blocks
   !> @param Ndim: dimensionality
   !> @param nc_m: number of local middle-level blocks
   !> @param head_array: head of each middle-level blocks
   !> @param bmat_Cptr: the structure containing H-tensor
   !> @param option_Cptr: the structure containing option
   !> @param ptree_Cptr: the structure containing process tree
   !> @param msh_Cptr: the structure containing points and ordering information
   subroutine C_BPACK_MD_Get_Local_Midlevel_Blocks(Ndim, nc_m, head_array,bmat_Cptr, option_Cptr, ptree_Cptr, msh_Cptr) bind(c, name="c_bpack_md_get_local_midlevel_blocks")
      implicit none
      integer Ndim
      integer nc_m(Ndim), Nrhs, head_array(*)
      integer idx_r(Ndim), inc_r(Ndim), nr(Ndim), idx_c(Ndim), inc_c(Ndim), nc(Ndim), group_n(Ndim), idx_c_m(Ndim)
      integer levelm,level_butterfly,index_j,group_n1,cnt,dim_i

      type(c_ptr), intent(in) :: bmat_Cptr
      type(c_ptr), intent(in) :: ptree_Cptr
      type(c_ptr), intent(in) :: option_Cptr
      type(c_ptr), intent(in) :: msh_Cptr

      type(Hoption), pointer::option
      type(Hstat), pointer::stats
      type(Bmatrix), pointer::bmat
      type(mesh), pointer::msh(:)
      type(matrixblock_MD),pointer::blocks

      type(proctree), pointer::ptree

      call c_f_pointer(bmat_Cptr, bmat)

      call c_f_pointer(option_Cptr, option)
      call c_f_pointer(ptree_Cptr, ptree)
      call c_f_pointer(msh_Cptr, msh, [Ndim])


      select case (option%format)
      case (HSS_MD)
         blocks => bmat%hss_bf_md%BP%LL(1)%matrices_block(1)
         level_butterfly = blocks%level_butterfly
         levelm = blocks%level_half
      case (HTENSOR)
         blocks => bmat%h_mat_md%BP%LL(1)%matrices_block(1)
         level_butterfly = bmat%h_mat_md%Maxlevel - blocks%level
         levelm = BF_Switchlevel(level_butterfly, option%pat_comp)
      case default
         write(*,*)'not supported format in C_BPACK_MD_Get_Local_Midlevel_Blocks:', option%format
         stop
      end select


      call GetLocalBlockRange_MD(ptree, blocks%pgno, levelm, level_butterfly, Ndim, 1, idx_r, inc_r, nr, idx_c, inc_c, nc, 'R')
      call assert(product(inc_c)==1,'inc_c has to be 1 for matrixblock_MD type')

      nc_m = nc
      idx_c_m = idx_c
      group_n = blocks%col_group
      group_n = group_n*2**(level_butterfly-levelm) + idx_c_m - 1

      cnt=0
      do dim_i=1,Ndim
         do index_j=1,nc_m(dim_i)
            cnt = cnt + 1
            group_n1 = group_n(dim_i) + index_j -1
            head_array(cnt) =  msh(dim_i)%basis_group(group_n1)%head - msh(dim_i)%idxs + 1
         enddo
         cnt = cnt + 1
         head_array(cnt) = msh(dim_i)%basis_group(group_n1)%tail+1 - msh(dim_i)%idxs + 1
         ! write(*,*)ptree%MyID, head_array(cnt-nc_m(dim_i):cnt)
      enddo

   end subroutine C_BPACK_MD_Get_Local_Midlevel_Blocks


!>**** C interface for getting matrix diagonal blocks at an arbitrary tree level
   !> Lightweight diagonal-block discovery for small block-diagonal preconditioners.
   !> This mirrors C_BPACK_Get_Anylevel_Blocks for process ownership, but avoids
   !> constructing a global BPACK matrix tree over all scatterers.
   subroutine C_BPACK_Construct_Init_Diaglevel_Simple(N, Ndim, Locations, ScatterTensor, level, nlocal_active, local_tensor_old, &
      nblock, block_info, diag_perm_size, diag_tensor_perm, mesh_range, route_capacity, local_diag_root, local_diag_gid, &
      local_diag_pos, option_Cptr, ptree_Cptr) bind(c, name="c_bpack_construct_init_diaglevel_simple")
      implicit none
      integer N, Ndim, level, nlocal_active, nblock, diag_perm_size, route_capacity
      real(kind=8) Locations(*)
      integer ScatterTensor(*), local_tensor_old(*), block_info(*), diag_tensor_perm(*), mesh_range(2)
      integer local_diag_root(*), local_diag_gid(*), local_diag_pos(*)
      type(c_ptr), intent(in) :: option_Cptr
      type(c_ptr), intent(in) :: ptree_Cptr

      type(Hoption), pointer :: option
      type(proctree), pointer :: ptree
      integer :: maxlevel_range, maxgroup, ngroup, info_stride, nblock_capacity, diag_perm_capacity
      integer :: group_n(1), bb, cnt, perm_needed, pgno, pos, head_g, tail_g, lhead_g, ltail_g
      integer :: ierr, rr, ii, total_active, route_counts_dummy
      integer, allocatable :: group_head(:), group_tail(:), perm(:), old2new(:)
      integer, allocatable :: recv_counts(:), recv_displs(:), active_tensor_all(:)
      integer, allocatable :: route_root_all(:), route_gid_all(:), route_pos_all(:)
      integer, allocatable :: perm_counts(:), perm_displs(:), perm_tensor_send(:)

      call c_f_pointer(option_Cptr, option)
      call c_f_pointer(ptree_Cptr, ptree)

      call assert(level >= 0, 'negative level is not supported in C_BPACK_Construct_Init_Diaglevel_Simple')
      call assert(N >= 2**level, 'too many diagonal blocks requested in C_BPACK_Construct_Init_Diaglevel_Simple')
      call assert(option%nogeo == 0, 'C_BPACK_Construct_Init_Diaglevel_Simple assumes nogeo=0')
      call assert(option%knn == 0, 'C_BPACK_Construct_Init_Diaglevel_Simple assumes knn=0')
      call assert(option%xyzsort == NATURAL .or. option%xyzsort == CKD, &
         'C_BPACK_Construct_Init_Diaglevel_Simple supports NATURAL or CKD ordering')

      maxlevel_range = max(level, ptree%nlevel)
      maxgroup = 2**(maxlevel_range + 1) - 1
      allocate(group_head(maxgroup))
      allocate(group_tail(maxgroup))
      call build_balanced_ranges(N, maxlevel_range, group_head, group_tail)

      call compute_simple_mesh_range(N, maxlevel_range, group_head, group_tail, mesh_range)

      nblock_capacity = nblock
      diag_perm_capacity = diag_perm_size
      info_stride = 8
      cnt = 0
      perm_needed = 0
      ngroup = 2**level
      do bb = 1, ngroup
         group_n(1) = ngroup + bb - 1
         pgno = GetMshGroup_Pgno(ptree, 1, group_n)
         if (IOwnPgrp(ptree, pgno)) then
            cnt = cnt + 1
            perm_needed = perm_needed + group_tail(group_n(1)) - group_head(group_n(1)) + 1
            if (cnt <= nblock_capacity) then
               pos = (cnt - 1)*info_stride
               head_g = group_head(group_n(1))
               tail_g = group_tail(group_n(1)) + 1
               lhead_g = max(head_g, mesh_range(1))
               ltail_g = min(tail_g, mesh_range(2))
               block_info(pos + 1) = head_g
               block_info(pos + 2) = tail_g
               block_info(pos + 3) = lhead_g
               block_info(pos + 4) = ltail_g
               block_info(pos + 5) = ptree%pgrp(pgno)%head
               block_info(pos + 6) = ptree%pgrp(pgno)%nproc
               block_info(pos + 7) = pgno
               block_info(pos + 8) = bb
            endif
         endif
      enddo

      nblock = cnt
      diag_perm_size = perm_needed
      if (nblock_capacity < cnt .or. diag_perm_capacity < perm_needed .or. route_capacity < nlocal_active) then
         deallocate(group_head)
         deallocate(group_tail)
         return
      endif

      if (ptree%MyID == Main_ID) then
         allocate(perm(N))
         call build_root_permutation(N, Ndim, Locations, level, group_head, group_tail, perm)
         allocate(old2new(N))
         do ii = 1, N
            old2new(perm(ii)) = ii
         enddo
      endif

      call scatter_diag_permutation()
      call route_local_scatterers()

      if (ptree%MyID == Main_ID) then
         deallocate(perm)
         deallocate(old2new)
      endif
      deallocate(group_head)
      deallocate(group_tail)

   contains

      subroutine build_balanced_ranges(Nunk, maxlevel, heads, tails)
         implicit none
         integer, intent(in) :: Nunk, maxlevel
         integer, intent(out) :: heads(:), tails(:)
         integer :: ll, gg, mid

         heads = 1
         tails = 0
         heads(1) = 1
         tails(1) = Nunk
         do ll = 0, maxlevel - 1
            do gg = 2**ll, 2**(ll + 1) - 1
               call assert(tails(gg) > heads(gg), 'detected zero-sized group in simple diagonal split')
               mid = heads(gg) + (tails(gg) - heads(gg))/2  ! (heads + tails overflows a 32-bit integer near 2^31 points)
               heads(2*gg) = heads(gg)
               tails(2*gg) = mid
               heads(2*gg + 1) = mid + 1
               tails(2*gg + 1) = tails(gg)
            enddo
         enddo
      end subroutine build_balanced_ranges

      subroutine compute_simple_mesh_range(Nunk, maxlevel, heads, tails, range_out)
         implicit none
         integer, intent(in) :: Nunk, maxlevel
         integer, intent(in) :: heads(:), tails(:)
         integer, intent(out) :: range_out(2)
         integer :: level_p, leaf, pg_leaf, proc

         range_out(1) = Nunk + 1
         range_out(2) = 1
         level_p = min(ptree%nlevel, maxlevel)
         do leaf = 1, 2**level_p
            pg_leaf = 2**level_p + leaf - 1
            proc = ptree%pgrp(pg_leaf)%head
            if (proc == ptree%MyID) then
               range_out(1) = min(range_out(1), heads(pg_leaf))
               range_out(2) = max(range_out(2), tails(pg_leaf) + 1)
            endif
         enddo
         if (range_out(1) > Nunk) then
            range_out(1) = 1
            range_out(2) = 1
         endif
      end subroutine compute_simple_mesh_range

      subroutine build_root_permutation(Nunk, Dimn, Locs, split_level, heads, tails, new2old)
         implicit none
         integer, intent(in) :: Nunk, Dimn, split_level
         real(kind=8), intent(in) :: Locs(*)
         integer, intent(in) :: heads(:), tails(:)
         integer, intent(out) :: new2old(:)
         integer :: ll, gg, mm, idx, dim_i, sortdirec
         real(kind=8), allocatable :: distance(:), xyzmin(:), xyzmax(:), xyzrange(:)
         integer, allocatable :: order(:), map_temp(:)

         do idx = 1, Nunk
            new2old(idx) = idx
         enddo
         if (split_level == 0) return

         allocate(xyzmin(Dimn))
         allocate(xyzmax(Dimn))
         allocate(xyzrange(Dimn))
         do ll = 0, split_level - 1
            do gg = 2**ll, 2**(ll + 1) - 1
               mm = tails(gg) - heads(gg) + 1
               allocate(distance(mm))
               if (option%xyzsort == NATURAL) then
                  do idx = heads(gg), tails(gg)
                     distance(idx - heads(gg) + 1) = dble(idx)
                  enddo
               else
                  xyzmin = 1d300
                  xyzmax = -1d300
                  do idx = heads(gg), tails(gg)
                     do dim_i = 1, Dimn
                        xyzmax(dim_i) = max(xyzmax(dim_i), Locs(int(new2old(idx) - 1, 8)*Dimn + dim_i))
                        xyzmin(dim_i) = min(xyzmin(dim_i), Locs(int(new2old(idx) - 1, 8)*Dimn + dim_i))
                     enddo
                  enddo
                  xyzrange = xyzmax - xyzmin
                  sortdirec = maxloc(xyzrange, 1)
                  do idx = heads(gg), tails(gg)
                     distance(idx - heads(gg) + 1) = Locs(int(new2old(idx) - 1, 8)*Dimn + sortdirec)
                  enddo
               endif

               allocate(order(mm))
               allocate(map_temp(mm))
               call quick_sort(distance, order, mm)
               do idx = 1, mm
                  map_temp(idx) = new2old(order(idx) + heads(gg) - 1)
               enddo
               do idx = 1, mm
                  new2old(idx + heads(gg) - 1) = map_temp(idx)
               enddo
               deallocate(map_temp)
               deallocate(order)
               deallocate(distance)
            enddo
         enddo
         deallocate(xyzrange)
         deallocate(xyzmax)
         deallocate(xyzmin)
      end subroutine build_root_permutation

      subroutine scatter_diag_permutation()
         implicit none
         integer :: rank_i, bb_i, group_idx, pgno_i, count_i, displ_i, total_perm

         allocate(perm_counts(ptree%nproc))
         allocate(perm_displs(ptree%nproc))
         perm_counts = 0
         do rank_i = 0, ptree%nproc - 1
            do bb_i = 1, ngroup
               group_idx = ngroup + bb_i - 1
               group_n(1) = group_idx
               pgno_i = GetMshGroup_Pgno(ptree, 1, group_n)
               if (rank_i >= ptree%pgrp(pgno_i)%head .and. rank_i <= ptree%pgrp(pgno_i)%tail) then
                  perm_counts(rank_i + 1) = perm_counts(rank_i + 1) + group_tail(group_idx) - group_head(group_idx) + 1
               endif
            enddo
         enddo
         total_perm = 0
         do rank_i = 1, ptree%nproc
            perm_displs(rank_i) = total_perm
            total_perm = total_perm + perm_counts(rank_i)
         enddo

         if (ptree%MyID == Main_ID) then
            allocate(perm_tensor_send(max(1,total_perm)))
            do rank_i = 0, ptree%nproc - 1
               displ_i = perm_displs(rank_i + 1)
               count_i = 0
               do bb_i = 1, ngroup
                  group_idx = ngroup + bb_i - 1
                  group_n(1) = group_idx
                  pgno_i = GetMshGroup_Pgno(ptree, 1, group_n)
                  if (rank_i >= ptree%pgrp(pgno_i)%head .and. rank_i <= ptree%pgrp(pgno_i)%tail) then
                     do ii = group_head(group_idx), group_tail(group_idx)
                        perm_tensor_send(displ_i + count_i + 1) = ScatterTensor(perm(ii))
                        count_i = count_i + 1
                     enddo
                  endif
               enddo
            enddo
         else
            allocate(perm_tensor_send(1))
         endif

         call MPI_Scatterv(perm_tensor_send, perm_counts, perm_displs, MPI_INTEGER, diag_tensor_perm, diag_perm_size, &
            MPI_INTEGER, Main_ID, ptree%Comm, ierr)
         deallocate(perm_tensor_send)
         deallocate(perm_displs)
         deallocate(perm_counts)
      end subroutine scatter_diag_permutation

      subroutine route_local_scatterers()
         implicit none
         integer :: item, old_idx, tensor_idx, new_idx, route_bb, lo, hi, mid, group_idx

         allocate(recv_counts(ptree%nproc))
         allocate(recv_displs(ptree%nproc))
         call MPI_Gather(nlocal_active, 1, MPI_INTEGER, recv_counts, 1, MPI_INTEGER, Main_ID, ptree%Comm, ierr)
         total_active = 0
         if (ptree%MyID == Main_ID) then
            do rr = 1, ptree%nproc
               recv_displs(rr) = total_active
               total_active = total_active + recv_counts(rr)
            enddo
            allocate(active_tensor_all(max(1,total_active)))
            allocate(route_root_all(max(1,total_active)))
            allocate(route_gid_all(max(1,total_active)))
            allocate(route_pos_all(max(1,total_active)))
         else
            recv_displs = 0
            allocate(active_tensor_all(1))
            allocate(route_root_all(1))
            allocate(route_gid_all(1))
            allocate(route_pos_all(1))
         endif

         call MPI_Gatherv(local_tensor_old, nlocal_active, MPI_INTEGER, active_tensor_all, recv_counts, recv_displs, &
            MPI_INTEGER, Main_ID, ptree%Comm, ierr)

         if (ptree%MyID == Main_ID) then
            do item = 1, total_active
               tensor_idx = active_tensor_all(item)
               lo = 1
               hi = N + 1
               do while (lo < hi)
                  mid = lo + (hi - lo)/2
                  if (ScatterTensor(mid) < tensor_idx) then
                     lo = mid + 1
                  else
                     hi = mid
                  endif
               enddo
               old_idx = lo
               call assert(old_idx >= 1 .and. old_idx <= N, 'invalid tensor id in simple diagonal routing')
               if (old_idx >= 1 .and. old_idx <= N) then
                  call assert(ScatterTensor(old_idx) == tensor_idx, 'failed to map tensor id to scatterer id in simple diagonal routing')
               endif
               new_idx = old2new(old_idx)
               lo = 1
               hi = ngroup
               do while (lo < hi)
                  mid = lo + (hi - lo)/2
                  group_idx = ngroup + mid - 1
                  if (group_tail(group_idx) < new_idx) then
                     lo = mid + 1
                  else
                     hi = mid
                  endif
               enddo
               route_bb = lo
               group_idx = ngroup + route_bb - 1
               call assert(new_idx >= group_head(group_idx) .and. new_idx <= group_tail(group_idx), &
                  'failed to route scatterer in simple diagonal constructor')
               group_n(1) = group_idx
               pgno = GetMshGroup_Pgno(ptree, 1, group_n)
               route_root_all(item) = ptree%pgrp(pgno)%head
               route_gid_all(item) = route_bb
               route_pos_all(item) = new_idx - group_head(group_idx)
            enddo
         endif

         call MPI_Scatterv(route_root_all, recv_counts, recv_displs, MPI_INTEGER, local_diag_root, nlocal_active, &
            MPI_INTEGER, Main_ID, ptree%Comm, ierr)
         call MPI_Scatterv(route_gid_all, recv_counts, recv_displs, MPI_INTEGER, local_diag_gid, nlocal_active, &
            MPI_INTEGER, Main_ID, ptree%Comm, ierr)
         call MPI_Scatterv(route_pos_all, recv_counts, recv_displs, MPI_INTEGER, local_diag_pos, nlocal_active, &
            MPI_INTEGER, Main_ID, ptree%Comm, ierr)

         deallocate(route_pos_all)
         deallocate(route_gid_all)
         deallocate(route_root_all)
         deallocate(active_tensor_all)
         deallocate(recv_displs)
         deallocate(recv_counts)
      end subroutine route_local_scatterers

   end subroutine C_BPACK_Construct_Init_Diaglevel_Simple


!>**** C interface for getting matrix diagonal blocks at an arbitrary tree level
   !> @param level: requested basis-group tree level. If level<0, use a format-dependent default split
   !> @param nblock: input capacity of block_info; output number of local/shared blocks touching this rank
   !> @param block_info: per-block data with stride 8:
   !>        global head, global tail+1, local-intersection head, local-intersection tail+1,
   !>        pgrp head rank, pgrp size, pgrp number, global block id
   !> @param mesh_range: global local-mesh range for this rank, [idxs, idxe+1]
   subroutine C_BPACK_Get_Anylevel_Blocks(level, nblock, block_info, mesh_range, bmat_Cptr, option_Cptr, ptree_Cptr, msh_Cptr) bind(c, name="c_bpack_get_anylevel_blocks")
      implicit none
      integer level, nblock, block_info(*), mesh_range(2)
      integer group_n(1), head_g, tail_g, lhead_g, ltail_g
      integer levelm, level_butterfly, diag_level, maxlevel_mat, bb, cnt, pgno, info_stride, pos, nblock_capacity

      type(c_ptr), intent(in) :: bmat_Cptr
      type(c_ptr), intent(in) :: ptree_Cptr
      type(c_ptr), intent(in) :: option_Cptr
      type(c_ptr), intent(in) :: msh_Cptr

      type(Hoption), pointer::option
      type(Bmatrix), pointer::bmat
      type(mesh), pointer::msh
      type(matrixblock), pointer::blocks
      type(proctree), pointer::ptree

      call c_f_pointer(bmat_Cptr, bmat)
      call c_f_pointer(option_Cptr, option)
      call c_f_pointer(ptree_Cptr, ptree)
      call c_f_pointer(msh_Cptr, msh)

      select case (option%format)
      case (HSS)
         blocks => bmat%hss_bf%BP%LL(1)%matrices_block(1)
         level_butterfly = blocks%level_butterfly
         levelm = blocks%level_half
         maxlevel_mat = bmat%hss_bf%Maxlevel
      case (HODLR)
         level_butterfly = bmat%ho_bf%Maxlevel
         levelm = level_butterfly/2
         maxlevel_mat = bmat%ho_bf%Maxlevel
      case (HMAT, BLR)
         level_butterfly = bmat%h_mat%Maxlevel
         levelm = level_butterfly/2
         maxlevel_mat = bmat%h_mat%Maxlevel
      case default
         write(*,*)'not supported format in C_BPACK_Get_Anylevel_Blocks:', option%format
         stop
      end select

      if (level < 0) then
         diag_level = level_butterfly - levelm
      else
         diag_level = level
      endif
      call assert(diag_level >= 0 .and. diag_level <= maxlevel_mat, 'invalid level in C_BPACK_Get_Anylevel_Blocks')

      mesh_range(1) = msh%idxs
      mesh_range(2) = msh%idxe + 1

      nblock_capacity = nblock
      info_stride = 8
      cnt = 0

      do bb = 1, 2**diag_level
         group_n(1) = 2**diag_level + bb - 1
         pgno = GetMshGroup_Pgno(ptree, 1, group_n)
         if (IOwnPgrp(ptree, pgno)) then
            cnt = cnt + 1
            if (cnt <= nblock_capacity) then
               pos = (cnt - 1)*info_stride

               head_g = msh%basis_group(group_n(1))%head
               tail_g = msh%basis_group(group_n(1))%tail + 1
               lhead_g = max(head_g, msh%idxs)
               ltail_g = min(tail_g, msh%idxe + 1)

               block_info(pos + 1) = head_g
               block_info(pos + 2) = tail_g
               block_info(pos + 3) = lhead_g
               block_info(pos + 4) = ltail_g
               block_info(pos + 5) = ptree%pgrp(pgno)%head
               block_info(pos + 6) = ptree%pgrp(pgno)%nproc
               block_info(pos + 7) = pgno
               block_info(pos + 8) = bb
            endif
         endif
      enddo

      nblock = cnt

   end subroutine C_BPACK_Get_Anylevel_Blocks


!>**** C interface for getting tensor-product diagonal blocks at an arbitrary tree level
   !> @param Ndim: dimensionality
   !> @param level: requested basis-group tree level. If level<0, use the legacy middle-level split
   !> @param nblock: input capacity of block_info; output number of local/shared blocks touching this rank
   !> @param block_info: per-block data with stride 4*Ndim+4:
   !>        global head, global tail+1, local-intersection head, local-intersection tail+1,
   !>        pgrp head rank, pgrp size, pgrp number, global block id
   !> @param mesh_range: global local-mesh range for this rank, [idxs(dim)], [idxe(dim)+1]
   subroutine C_BPACK_MD_Get_Anylevel_Blocks(Ndim, level, nblock, block_info, mesh_range, bmat_Cptr, option_Cptr, ptree_Cptr, msh_Cptr) bind(c, name="c_bpack_md_get_anylevel_blocks")
      implicit none
      integer Ndim
      integer level, nblock, block_info(*), mesh_range(2*Ndim)
      integer idx_block(Ndim), dims(Ndim), group_n(Ndim), head_g(Ndim), tail_g(Ndim), lhead_g(Ndim), ltail_g(Ndim)
      integer levelm, level_butterfly, diag_level, maxlevel_mat, bb, cnt, dim_i, pgno, info_stride, pos, nblock_capacity

      type(c_ptr), intent(in) :: bmat_Cptr
      type(c_ptr), intent(in) :: ptree_Cptr
      type(c_ptr), intent(in) :: option_Cptr
      type(c_ptr), intent(in) :: msh_Cptr

      type(Hoption), pointer::option
      type(Bmatrix), pointer::bmat
      type(mesh), pointer::msh(:)
      type(matrixblock_MD),pointer::blocks
      type(proctree), pointer::ptree

      call c_f_pointer(bmat_Cptr, bmat)
      call c_f_pointer(option_Cptr, option)
      call c_f_pointer(ptree_Cptr, ptree)
      call c_f_pointer(msh_Cptr, msh, [Ndim])

      select case (option%format)
      case (HSS_MD)
         blocks => bmat%hss_bf_md%BP%LL(1)%matrices_block(1)
         level_butterfly = blocks%level_butterfly
         levelm = blocks%level_half
         maxlevel_mat = bmat%hss_bf_md%Maxlevel
      case (HTENSOR)
         blocks => bmat%h_mat_md%BP%LL(1)%matrices_block(1)
         level_butterfly = int((bmat%h_mat_md%Maxlevel - blocks%level)/2)*2
         levelm = BF_Switchlevel(level_butterfly, option%pat_comp)
         maxlevel_mat = bmat%h_mat_md%Maxlevel
      case default
         write(*,*)'not supported format in C_BPACK_MD_Get_Anylevel_Blocks:', option%format
         stop
      end select

      if (level < 0) then
         diag_level = level_butterfly - levelm
      else
         diag_level = level
      endif
      call assert(diag_level >= 0 .and. diag_level <= maxlevel_mat, 'invalid level in C_BPACK_MD_Get_Anylevel_Blocks')

      do dim_i=1,Ndim
         mesh_range(dim_i) = msh(dim_i)%idxs
         mesh_range(Ndim+dim_i) = msh(dim_i)%idxe + 1
      enddo

      nblock_capacity = nblock
      info_stride = 4*Ndim + 4
      dims = 2**diag_level
      cnt = 0

      do bb = 1, product(dims)
         call SingleIndexToMultiIndex(Ndim, dims, bb, idx_block)
         group_n = blocks%col_group*2**diag_level + idx_block - 1
         pgno = GetMshGroup_Pgno(ptree, Ndim, group_n)
         if (IOwnPgrp(ptree, pgno)) then
            cnt = cnt + 1
            if (cnt <= nblock_capacity) then
               pos = (cnt - 1)*info_stride
               do dim_i=1,Ndim
                  head_g(dim_i) = msh(dim_i)%basis_group(group_n(dim_i))%head
                  tail_g(dim_i) = msh(dim_i)%basis_group(group_n(dim_i))%tail + 1
                  lhead_g(dim_i) = max(head_g(dim_i), msh(dim_i)%idxs)
                  ltail_g(dim_i) = min(tail_g(dim_i), msh(dim_i)%idxe + 1)

                  block_info(pos + dim_i) = head_g(dim_i)
                  block_info(pos + Ndim + dim_i) = tail_g(dim_i)
                  block_info(pos + 2*Ndim + dim_i) = lhead_g(dim_i)
                  block_info(pos + 3*Ndim + dim_i) = ltail_g(dim_i)
               enddo
               block_info(pos + 4*Ndim + 1) = ptree%pgrp(pgno)%head
               block_info(pos + 4*Ndim + 2) = ptree%pgrp(pgno)%nproc
               block_info(pos + 4*Ndim + 3) = pgno
               block_info(pos + 4*Ndim + 4) = bb
            endif
         endif
      enddo

      nblock = cnt

      ! if(ptree%MyID == Main_ID .and. option%verbosity >= 0) then
      !    if(nblock_capacity >= nblock) then
      !       write(*,*) 'local block count on rank 0 at level', diag_level, ':', nblock, block_info(1:nblock*info_stride)
      !    else
      !       write(*,*) 'local block count on rank 0 at level', diag_level, ':', nblock, 'capacity', nblock_capacity
      !    endif
      ! endif

   end subroutine C_BPACK_MD_Get_Anylevel_Blocks



!>**** C interface of a blackbox iterative solver with separate operator and preconditioner callbacks
   !> @param x: local solution vector
   !> @param b: local RHS
   !> @param Nloc: size of local RHS
   !> @param Nrhs: number of RHSs
   !> @param option_Cptr: the structure containing option
   !> @param stats_Cptr: the structure containing statistics
   !> @param ptree_Cptr: the structure containing process tree
   !> @param C_QuantApp: the C_pointer to user-defined quantities required to for entry evaluation,sampling,distance and compressibility test (in)
   !> @param ker_Cptr: the structure containing kernel quantities
   !> @param C_FuncHMatVec: the C_pointer to user-provided function to multiply A and A* with vectors (in)
   !> @param C_FuncHPreconMatVec: the C_pointer to user-provided function to apply the preconditioner (in)
   subroutine C_BPACK_Iter_Usermatvec_Precon(x, b, Nloc, Nrhs, option_Cptr, stats_Cptr, ptree_Cptr, ker_Cptr, C_FuncHMatVec, C_FuncHPreconMatVec, C_QuantApp) bind(c, name="c_bpack_iter_usermatvec_precon")
      implicit none

      integer Nloc, Nrhs
      DT::x(Nloc, Nrhs), b(Nloc, Nrhs)

      type(c_ptr), intent(in) :: ptree_Cptr
      type(c_ptr), intent(in) :: option_Cptr
      type(c_ptr), intent(in) :: stats_Cptr
      type(c_ptr) :: ker_Cptr
      type(c_funptr), intent(in), value, target :: C_FuncHMatVec
      type(c_funptr), intent(in), value, target :: C_FuncHPreconMatVec
      type(c_ptr), intent(in), target :: C_QuantApp

      type(Hoption), pointer::option
      type(Hstat), pointer::stats
      type(proctree), pointer::ptree
      type(kernelquant), pointer::ker

      real(kind=8):: rel_error, error, n1, n2
      integer ii, iter

      call c_f_pointer(option_Cptr, option)
      call c_f_pointer(stats_Cptr, stats)
      call c_f_pointer(ptree_Cptr, ptree)
      allocate (ker)

      !>**** register the user-defined function and type in ker
      ker%C_QuantApp => C_QuantApp
      ker%C_FuncHMatVec => C_FuncHMatVec
      ker%C_FuncHPreconMatVec => C_FuncHPreconMatVec

      stats%Flop_Sol = 0
      stats%Time_Sol = 0

      if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) "Iterative Solve ......"

      n1 = MPI_Wtime()
      do ii = 1, Nrhs
         iter = 0
         rel_error = option%tol_itersol
         call BPACK_Z_iter_usermatvec_precon(option%n_iter, Nloc, b(:, ii), x(:, ii), rel_error, iter, &
            matvec_user_C, matvec_precon_user_C, ptree, option, stats, ker)
      end do
      n2 = MPI_Wtime()
      stats%Time_Sol = stats%Time_Sol + n2 - n1

      if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) "Iterative Solve finished"
      if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) "    "

      ker_Cptr = c_loc(ker)

   end subroutine C_BPACK_Iter_Usermatvec_Precon




!>**** C interface of a blackbox tensor iterative solver with separate operator and preconditioner callbacks
   !> @param x: local solution vector
   !> @param b: local RHS
   !> @param Nloc: size of local RHS
   !> @param Nrhs: number of RHSs
   !> @param option_Cptr: the structure containing option
   !> @param stats_Cptr: the structure containing statistics
   !> @param ptree_Cptr: the structure containing process tree
   !> @param C_QuantApp: the C_pointer to user-defined quantities required to for entry evaluation,sampling,distance and compressibility test (in)
   !> @param ker_Cptr: the structure containing kernel quantities
   !> @param C_FuncHMatVec_MD: the C_pointer to user-provided function to multiply A and A* with vectors (in)
   !> @param C_FuncHPreconMatVec_MD: the C_pointer to user-provided function to apply the tensor preconditioner (in)
   subroutine C_BPACK_MD_Iter_Usermatvec_Precon(Ndim, x, b, Nloc, Nrhs, option_Cptr, stats_Cptr, ptree_Cptr, ker_Cptr, C_FuncHMatVec_MD, C_FuncHPreconMatVec_MD, C_QuantApp) bind(c, name="c_bpack_md_iter_usermatvec_precon")
      implicit none
      integer Ndim
      integer Nloc(Ndim), Nrhs
      DT::x(product(Nloc), Nrhs), b(product(Nloc), Nrhs)

      type(c_ptr), intent(in) :: ptree_Cptr
      type(c_ptr), intent(in) :: option_Cptr
      type(c_ptr), intent(in) :: stats_Cptr
      type(c_ptr) :: ker_Cptr
      type(c_funptr), intent(in), value, target :: C_FuncHMatVec_MD
      type(c_funptr), intent(in), value, target :: C_FuncHPreconMatVec_MD
      type(c_ptr), intent(in), target :: C_QuantApp

      type(Hoption), pointer::option
      type(Hstat), pointer::stats
      type(proctree), pointer::ptree
      type(kernelquant), pointer::ker

      real(kind=8):: rel_error, error, n1, n2
      integer ii, iter

      call c_f_pointer(option_Cptr, option)
      call c_f_pointer(stats_Cptr, stats)
      call c_f_pointer(ptree_Cptr, ptree)
      allocate (ker)

      !>**** register the user-defined function and type in ker
      ker%C_QuantApp => C_QuantApp
      ker%C_FuncHMatVec_MD => C_FuncHMatVec_MD
      ker%C_FuncHPreconMatVec_MD => C_FuncHPreconMatVec_MD

      stats%Flop_Sol = 0
      stats%Time_Sol = 0

      if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) "Iterative Solve ......"

      n1 = MPI_Wtime()
      do ii = 1, Nrhs
         iter = 0
         rel_error = option%tol_itersol
         call BPACK_MD_Z_iter_usermatvec_precon(Ndim, option%n_iter, Nloc, b(:, ii), x(:, ii), rel_error, iter, &
            matvec_user_C_MD, matvec_precon_user_C_MD, ptree, option, stats, ker)
      end do
      n2 = MPI_Wtime()
      stats%Time_Sol = stats%Time_Sol + n2 - n1

      if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) "Iterative Solve finished"
      if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) "    "

      ker_Cptr = c_loc(ker)

   end subroutine C_BPACK_MD_Iter_Usermatvec_Precon




!>**** C interface of butterfly-vector multiplication
   !> @param xin: input vector
   !> @param Ninloc: size of local input vectors
   !> @param xout: output vector
   !> @param Noutloc: size of local output vectors
   !> @param Ncol: number of vectors
   !> @param bf_for_Cptr: the structure containing butterfly
   !> @param option_Cptr: the structure containing options
   !> @param stats_Cptr: the structure containing statistics
   !> @param ptree_Cptr: the structure containing process tree
   !> @param trans: 'N', 'C' or 'T'
   subroutine C_BF_Mult(trans, xin, xout, Ninloc, Noutloc, Ncol, bf_for_Cptr, option_Cptr, stats_Cptr, ptree_Cptr) bind(c, name="c_bf_mult")
      implicit none
      real(kind=8) t1, t2
      integer Ninloc, Noutloc, Ncol
      DT, target::xin(Ninloc, Ncol), xout(Noutloc, Ncol)
      DT, allocatable::xconj(:, :)

      character(kind=c_char, len=1) :: trans(*)
      type(c_ptr), intent(in) :: bf_for_Cptr
      type(c_ptr), intent(in) :: ptree_Cptr
      type(c_ptr), intent(in) :: stats_Cptr
      type(c_ptr), intent(in) :: option_Cptr

      integer strlen
      character(len=:), allocatable :: str
      type(Hstat), pointer::stats
      type(Hoption), pointer::option
      type(matrixblock), pointer::blocks

      type(proctree), pointer::ptree
      integer(c_int) :: gpu_info
      real(c_double) :: gpu_flops

      t1 = MPI_Wtime()

      strlen = 1
      ! do while(trans(strlen) /= c_null_char)
      ! strlen = strlen + 1
      ! enddo
      ! strlen = strlen -1
      allocate (character(len=strlen) :: str)
      str = transfer(trans(1:strlen), str)

      call c_f_pointer(bf_for_Cptr, blocks)
      call c_f_pointer(stats_Cptr, stats)
      call c_f_pointer(option_Cptr, option)
      call c_f_pointer(ptree_Cptr, ptree)
      stats%Flop_Tmp = 0
      stats%Flop_C_Mult = 0
      stats%Time_C_Mult = 0
      stats%Time_C_Mult_Wrapper = 0
      stats%Time_C_Mult_Block = 0
      stats%Time_C_Mult_Init = 0
      stats%Time_C_Mult_Right = 0
      stats%Time_C_Mult_All2All = 0
      stats%Time_C_Mult_Middle = 0
      stats%Time_C_Mult_Left = 0
      stats%Time_C_Mult_Cleanup = 0
      stats%Time_C_Mult_RedistIn = 0
      stats%Time_C_Mult_RedistOut = 0
      stats%Time_C_Mult_Level = 0
      stats%Time_C_Mult_TransPlan = 0
      stats%Time_C_Mult_RedistSelf = 0
      stats%Time_C_Mult_RedistPack = 0
      stats%Time_C_Mult_RedistMPI = 0
      stats%Time_C_Mult_RedistUnpack = 0
      stats%Time_C_Mult_RedistSetup = 0
      stats%Time_C_Mult_RedistSetupLocal = 0
      stats%Time_C_Mult_RedistAlloc = 0
      stats%Time_C_Mult_RedistFree = 0
      stats%Time_C_Mult_RedistTotal = 0
      stats%Time_C_Mult_Pack = 0
      stats%Time_C_Mult_Full = 0
      stats%Time_C_Mult_Unpack = 0
      stats%Time_C_Mult_Final = 0
      stats%Time_C_Mult_Reshape = 0
      stats%Time_C_Mult_Gemm = 0
      stats%Time_C_Mult_Reshape_Init = 0
      stats%Time_C_Mult_Reshape_Right = 0
      stats%Time_C_Mult_Reshape_Middle = 0
      stats%Time_C_Mult_Reshape_Left = 0
      stats%Time_C_Mult_Reshape_Final = 0
      stats%Time_C_Mult_FFT_Total = 0
      stats%Time_C_Mult_FFT_Check = 0
      stats%Time_C_Mult_FFT_Apply = 0
      stats%Time_C_Mult_FFT_Alloc = 0
      stats%Time_C_Mult_FFT_Input = 0
      stats%Time_C_Mult_FFT_Forward = 0
      stats%Time_C_Mult_FFT_Multiply = 0
      stats%Time_C_Mult_FFT_Backward = 0
      stats%Time_C_Mult_FFT_Output = 0
      !>**** on the device when the options ask for it (GPU_BACKEND/bf_gpu),
      !> which writes all of xout; gpu_info 1: it declined, or was not asked,
      !> and the host runs it.  The two whole-array passes over xout (the
      !> zeroing, the scale_factor) are serial and cost more than the device
      !> product itself at 64+ columns, so neither runs when it changes nothing.
      gpu_info = 1
      if (BF_gpu_mult_ok(blocks, option)) then
         call c_bf_gpu_mult_host(bf_for_Cptr, ptree_Cptr, trans(1), Ncol, c_loc(xin), Ninloc, &
                                 c_loc(xout), Noutloc, gpu_flops, gpu_info)
         if (gpu_info == 0) stats%Flop_Tmp = stats%Flop_Tmp + gpu_flops
      endif
      if (gpu_info /= 0) then
      xout = 0
      if (trim(str) == 'N') then
         call BF_block_MVP_dat(blocks, 'N', Noutloc, Ninloc, Ncol, xin, Ninloc, xout,Noutloc, BPACK_cone, BPACK_czero, ptree, stats)
      elseif (trim(str) == 'T') then
         call BF_block_MVP_dat(blocks, 'T', Ninloc, Noutloc, Ncol, xin, Ninloc, xout, Noutloc, BPACK_cone, BPACK_czero, ptree, stats)
      else
         !>**** the host's sweeps take 'N' and 'T' only: op^H x = conj(op^T conj(x)),
         !> through a copy, since xin is the caller's
         call BPACK_require(trim(str) == 'C', 'C_BF_Mult: trans must be N, T or C')
#if DAT==0 || DAT==2
         allocate (xconj(Ninloc, Ncol))
         xconj = conjg(xin)
         call BF_block_MVP_dat(blocks, 'T', Ninloc, Noutloc, Ncol, xconj, Ninloc, xout, Noutloc, BPACK_cone, BPACK_czero, ptree, stats)
         xout = conjg(xout)
         deallocate (xconj)
#else
         call BF_block_MVP_dat(blocks, 'T', Ninloc, Noutloc, Ncol, xin, Ninloc, xout, Noutloc, BPACK_cone, BPACK_czero, ptree, stats)
#endif
      endif
      endif

      t2 = MPI_Wtime()

      if (option%scale_factor /= 1d0) xout = xout/option%scale_factor

      stats%Time_C_Mult_Wrapper = stats%Time_C_Mult_Wrapper + t2 - t1
      stats%Time_C_Mult = stats%Time_C_Mult + t2 - t1
      stats%Flop_C_Mult = stats%Flop_C_Mult + stats%Flop_Tmp

      ! write(*,*)t2-t1
      deallocate (str)
   end subroutine C_BF_Mult

!>**** C interface of BP multiplication on reordered, distributed vectors.
   !> trans = 'N', 'T', or 'C'; vectors are column-major (local dimension,Ncol).
   !> Input/output buffers must not overlap. The result is divided by scale_factor,
   !> matching C_BF_Mult. Swap local row/column sizes for 'T' and 'C'.
   subroutine C_BP_Mult(trans, xin, xout, Ninloc, Noutloc, Ncol, bp_Cptr, option_Cptr, stats_Cptr, ptree_Cptr) bind(c, name="c_bp_mult")
      implicit none
      character(kind=c_char, len=1) :: trans(*)
      integer :: Ninloc, Noutloc, Ncol
      DT :: xin(Ninloc, Ncol), xout(Noutloc, Ncol)
      DT, allocatable :: xin_conj(:, :)
      type(c_ptr), intent(in) :: bp_Cptr, option_Cptr, stats_Cptr, ptree_Cptr
      type(C_BP_handle), pointer :: handle
      type(Hoption), pointer :: option
      type(Hstat), pointer :: stats
      type(proctree), pointer :: ptree
      type(matrixblock), pointer :: blocks
      character :: op
      real(kind=8) :: t1, t2

      call c_f_pointer(bp_Cptr, handle)
      call c_f_pointer(option_Cptr, option)
      call c_f_pointer(stats_Cptr, stats)
      call c_f_pointer(ptree_Cptr, ptree)
      op = trans(1)
      call assert(op == 'N' .or. op == 'T' .or. op == 'C', 'C_BP_Mult: trans must be N, T, or C')
      blocks => handle%BP%LL(1)%matrices_block(1)
      if (op == 'N') then
         call assert(Ninloc == blocks%N_loc .and. Noutloc == blocks%M_loc, 'C_BP_Mult: incorrect local dimensions')
      else
         call assert(Ninloc == blocks%M_loc .and. Noutloc == blocks%N_loc, 'C_BP_Mult: incorrect transposed local dimensions')
      endif
      call assert(Ncol >= 0, 'C_BP_Mult: negative number of vectors')
      call assert(option%scale_factor /= 0, 'C_BP_Mult: scale_factor must be nonzero')
      t1 = MPI_Wtime()
      stats%Flop_Tmp = 0
      stats%Flop_C_Mult = 0
      stats%Time_C_Mult = 0
      stats%Time_C_Mult_Wrapper = 0
      stats%Time_C_Mult_Block = 0
      stats%Time_C_Mult_Init = 0
      stats%Time_C_Mult_Right = 0
      stats%Time_C_Mult_All2All = 0
      stats%Time_C_Mult_Middle = 0
      stats%Time_C_Mult_Left = 0
      stats%Time_C_Mult_Cleanup = 0
      stats%Time_C_Mult_RedistIn = 0
      stats%Time_C_Mult_RedistOut = 0
      stats%Time_C_Mult_Level = 0
      stats%Time_C_Mult_TransPlan = 0
      stats%Time_C_Mult_RedistSelf = 0
      stats%Time_C_Mult_RedistPack = 0
      stats%Time_C_Mult_RedistMPI = 0
      stats%Time_C_Mult_RedistUnpack = 0
      stats%Time_C_Mult_RedistSetup = 0
      stats%Time_C_Mult_RedistSetupLocal = 0
      stats%Time_C_Mult_RedistAlloc = 0
      stats%Time_C_Mult_RedistFree = 0
      stats%Time_C_Mult_RedistTotal = 0
      stats%Time_C_Mult_Pack = 0
      stats%Time_C_Mult_Full = 0
      stats%Time_C_Mult_Unpack = 0
      stats%Time_C_Mult_Final = 0
      stats%Time_C_Mult_Reshape = 0
      stats%Time_C_Mult_Gemm = 0
      stats%Time_C_Mult_Reshape_Init = 0
      stats%Time_C_Mult_Reshape_Right = 0
      stats%Time_C_Mult_Reshape_Middle = 0
      stats%Time_C_Mult_Reshape_Left = 0
      stats%Time_C_Mult_Reshape_Final = 0
      stats%Time_C_Mult_FFT_Total = 0
      stats%Time_C_Mult_FFT_Check = 0
      stats%Time_C_Mult_FFT_Apply = 0
      stats%Time_C_Mult_FFT_Alloc = 0
      stats%Time_C_Mult_FFT_Input = 0
      stats%Time_C_Mult_FFT_Forward = 0
      stats%Time_C_Mult_FFT_Multiply = 0
      stats%Time_C_Mult_FFT_Backward = 0
      stats%Time_C_Mult_FFT_Output = 0
      xout = 0
      ! Bplus_block_MVP_dat implements N/T. Use A^H*x = conjg(A^T*conjg(x))
      ! for C without modifying the caller's input buffer.
      if (op == 'C') then
#if DAT==0 || DAT==2
         allocate(xin_conj(Ninloc, Ncol))
         xin_conj = conjg(xin)
         call BP_Mult(handle%BP, 'T', xin_conj, xout, Ninloc, Noutloc, Ncol, ptree, stats)
         xout = conjg(xout)
#else
         call BP_Mult(handle%BP, 'T', xin, xout, Ninloc, Noutloc, Ncol, ptree, stats)
#endif
      else
         call BP_Mult(handle%BP, op, xin, xout, Ninloc, Noutloc, Ncol, ptree, stats)
      endif
      xout = xout/option%scale_factor
      t2 = MPI_Wtime()
      stats%Time_C_Mult_Wrapper = stats%Time_C_Mult_Wrapper + t2 - t1
      stats%Time_C_Mult = stats%Time_C_Mult + t2 - t1
      stats%Flop_C_Mult = stats%Flop_C_Mult + stats%Flop_Tmp
   end subroutine C_BP_Mult

!>**** C interface of parallel extraction of a list of intersections from a block
   !> @param block_Cptr: the structure containing the block
   !> @param option_Cptr: the structure containing option
   !> @param stats_Cptr: the structure containing statistics
   !> @param ptree_Cptr: the structure containing process tree
   !> @param msh_Cptr: the structure containing points and ordering information
   !> @param pgidx: 1D array containing the process group number of each intersection, the number starts from 0
   !> @param Npmap: number of process groups
   !> @param pmaps: 2D array (Npmapx3) containing number of process rows, number of process columns, and starting process ID in each intersection
   !> @param Ninter: number of intersections
   !> @param allrows: 1D array containing the global row indices (in original order starting from 1 to M) stacked together
   !> @param allcols: 1D array containing the global column indices (in original order starting from 1 to N) stacked together
   !> @param alldat_loc: 1D array containing the local entry values defined by pmaps (in column major) stacked together
   !> @param rowidx: 1D array containing sizes of rows of each intersection
   !> @param colidx: 1D array containing sizes of columns of each intersection
   !> @param Nallrows: total number of rows
   !> @param Nallcols: total number of columns
   !> @param Nalldat_loc: total number of local entries
   subroutine C_BF_ExtractElement(block_Cptr, option_Cptr, msh_Cptr, stats_Cptr, ptree_Cptr, Ninter, Nallrows, Nallcols, Nalldat_loc, allrows, allcols, alldat_loc, rowidx, colidx, pgidx, Npmap, pmaps) bind(c, name="c_bf_extractelement")
      implicit none

      type(intersect), allocatable::inters(:)
      real(kind=8)::n0, n1, n2, n3, n4, n5
      integer Ntest, passflag
      integer Nallrows, Nallcols
      integer*8 Nalldat_loc
      integer nsproc1, nsproc2, nprow, npcol, nprow1D, npcol1D, myrow, mycol, nprow1, npcol1, myrow1, mycol1, nprow2, npcol2, myrow2, mycol2, myArows, myAcols, rank1, rank2, ierr, MyID
      integer:: cridx, info
      integer, allocatable::rows(:), cols(:)
      DT, allocatable:: Vin(:, :), Vout1(:, :), Vout2(:, :), Vinter(:, :), Mat(:, :)
      integer::descVin(9), descVout(9), descVinter(9), descFull(9), descButterflyU(9), descButterflyV(9)
      integer N, M, i, j, ii, jj, nn, myi, myj, iproc, jproc, rmax
      integer edge_n, edge_m, rank
      real(kind=8):: fnorm1, fnorm0, rtemp1 = 0, rtemp0 = 0
      real(kind=8):: a, v1, v2, v3
      DT:: value1, value2, value3
      type(list)::lstr, lstc, lstblk
      type(nod), pointer::cur, curr, curc, curri, curci
      class(*), pointer::ptr, ptrr, ptrc, ptrri, ptrci
      integer::head, tail, idx, pp, pgno, nr_loc, nc_loc
      type(matrixblock), pointer::blocks
      integer num_blocks, idx_row, idx_col, idx_dat
      integer:: allrows(Nallrows), allcols(Nallcols)
      integer, allocatable::datidx(:)
      integer:: Ninter, nr, nc, ntot_loc
      DT,target::alldat_loc(Nalldat_loc)
      integer::colidx(Ninter), rowidx(Ninter), pgidx(Ninter)
      integer::Npmap, pmaps(Npmap, 3), flag2D
      type(iarray)::lst
      type(matrixblock), pointer::blocks_o
      integer, allocatable:: allrows1(:), allcols1(:), pgidx1(:)

      type(c_ptr), intent(in) :: block_Cptr
      type(c_ptr), intent(in) :: ptree_Cptr
      type(c_ptr), intent(in) :: option_Cptr
      type(c_ptr), intent(in) :: msh_Cptr
      type(c_ptr), intent(in) :: stats_Cptr

      type(Hoption), pointer::option
      type(Hstat), pointer::stats
      type(Bmatrix), pointer::bmat
      type(proctree), pointer::ptree
      type(mesh), pointer::msh
      real(kind=8) t1, t2
      integer(c_int) :: gpu_info
      real(c_double) :: gpu_flops
      type(c_ptr) :: gpu_dat

      t1 = MPI_Wtime()

      call c_f_pointer(block_Cptr, blocks_o)
      call c_f_pointer(option_Cptr, option)
      call c_f_pointer(stats_Cptr, stats)
      call c_f_pointer(ptree_Cptr, ptree)
      call c_f_pointer(msh_Cptr, msh)

      stats%Flop_C_Extract = 0
      stats%Time_C_Extract = 0

      !>**** on the device when the options ask for it and it can
      !> (GPU_BACKEND/bf_gpu/bf_extract.hpp); gpu_info 1: the host runs it
      gpu_info = 1
      if (BF_gpu_extract_ok(blocks_o, option)) then
         gpu_dat = c_null_ptr
         if (Nalldat_loc > 0) gpu_dat = c_loc(alldat_loc(1))
         call c_bf_gpu_extract(block_Cptr, ptree_Cptr, Ninter, allrows, allcols, rowidx, colidx, pgidx, Npmap, &
                               pmaps, gpu_dat, Nalldat_loc, gpu_flops, gpu_info)
         if (gpu_info == 0) stats%Flop_Tmp = gpu_flops
      endif
      !>**** on several ranks, every intersection whole to one rank (1 x 1
      !> grids): this rank's rows on the device, sent straight to the owners
      !> (BF_extract_owned_gpu); the same choice on every rank of the group
      if (gpu_info /= 0 .and. ptree%pgrp(blocks_o%pgno)%nproc > 1 .and. blocks_o%style /= 1) then
         if (BF_gpu_extract_ok(blocks_o, option)) then
            if (all(pmaps(:, 1) == 1) .and. all(pmaps(:, 2) == 1)) then
               allocate (allrows1(max(sum(rowidx), 1)), allcols1(max(sum(colidx), 1)), pgidx1(max(Ninter, 1)))
               if (sum(rowidx) > 0) allrows1(1:sum(rowidx)) = allrows(1:sum(rowidx))
               if (sum(colidx) > 0) allcols1(1:sum(colidx)) = allcols(1:sum(colidx)) + blocks_o%M
               if (Ninter > 0) pgidx1(1:Ninter) = pgidx(1:Ninter) + 1
               call BF_extract_owned_gpu(blocks_o, ptree, msh, stats, Ninter, allrows1, allcols1, rowidx, colidx, &
                                         pgidx1, Npmap, pmaps, alldat_loc, gpu_info)
               deallocate (allrows1, allcols1, pgidx1)
            endif
         endif
      endif

      if (gpu_info /= 0) then
      idx_row = sum(rowidx)
      allocate (allrows1(idx_row))
      allrows1 = allrows
      idx_col = sum(colidx)
      allocate (allcols1(idx_col))
      allcols1 = allcols + blocks_o%M
      allocate (pgidx1(Ninter))
      pgidx1 = pgidx + 1

      ! do ii=1,idx_row
      ! write(*,*)'row',ii,allrows1(ii)
      ! enddo

      ! do jj=1,idx_col
      ! write(*,*)'col',jj,allcols1(jj)
      ! enddo

      call BF_ExtractElement(blocks_o, option, msh, stats, ptree, Ninter, allrows1, allcols1, alldat_loc, rowidx, colidx, pgidx1, Npmap, pmaps)

      deallocate (allrows1)
      deallocate (allcols1)
      deallocate (pgidx1)
      endif

      t2 = MPI_Wtime()

      stats%Time_C_Extract = stats%Time_C_Extract + t2 - t1
      stats%Flop_C_Extract = stats%Flop_C_Extract + stats%Flop_Tmp

   end subroutine C_BF_ExtractElement

!>**** C interface of parallel extraction of a list of intersections from a Bmat matrix
   !> @param Ninter: number of intersections
   !> @param allrows: 1D array containing the global row indices (in original order starting from 0) stacked together
   !> @param allcols: 1D array containing the global column indices (in original order starting from 0) stacked together
   !> @param alldat_loc: 1D array containing the local entry values defined by pmaps (in column major) stacked together
   !> @param rowidx: 1D array containing sizes of rows of each intersection
   !> @param colidx: 1D array containing sizes of columns of each intersection
   !> @param pgidx: 1D array containing the process group number of each intersection, the number starts from 0
   !> @param Npmap: number of process groups
   !> @param pmaps: 2D array (Npmapx3) containing number of process rows, number of process columns, and starting process ID in each intersection
   !> @param bmat_Cptr: the structure containing BPACK
   !> @param option_Cptr: the structure containing option
   !> @param stats_Cptr: the structure containing statistics
   !> @param ptree_Cptr: the structure containing process tree
   !> @param msh_Cptr: the structure containing points and ordering information
   !> @param Nallrows: total number of rows
   !> @param Nallcols: total number of columns
   !> @param Nalldat_loc: total number of local entries
   subroutine C_BPACK_ExtractElement(bmat_Cptr, option_Cptr, msh_Cptr, stats_Cptr, ptree_Cptr, Ninter, Nallrows, Nallcols, Nalldat_loc, allrows, allcols, alldat_loc, rowidx, colidx, pgidx, Npmap, pmaps) bind(c, name="c_bpack_extractelement_fortran")
      implicit none
      type(c_ptr), intent(in) :: bmat_Cptr
      type(c_ptr), intent(in) :: ptree_Cptr
      type(c_ptr), intent(in) :: option_Cptr
      type(c_ptr), intent(in) :: msh_Cptr
      type(c_ptr), intent(in) :: stats_Cptr

      type(Hoption), pointer::option
      type(Hstat), pointer::stats
      type(Bmatrix), pointer::bmat
      type(proctree), pointer::ptree
      type(mesh), pointer::msh
      integer*8 Nalldat_loc
      integer Nallrows, Nallcols
      integer:: allrows(Nallrows), allcols(Nallcols)
      integer, allocatable:: allrows1(:), allcols1(:), pgidx1(:)
      integer:: Ninter, idx_row, idx_col
      DT,target::alldat_loc(Nalldat_loc)
      integer::colidx(Ninter), rowidx(Ninter), pgidx(Ninter)
      integer::Npmap, pmaps(Npmap, 3)
      real(kind=8) t1, t2

      t1 = MPI_Wtime()

      call c_f_pointer(bmat_Cptr, bmat)
      call c_f_pointer(option_Cptr, option)
      call c_f_pointer(stats_Cptr, stats)
      call c_f_pointer(ptree_Cptr, ptree)
      call c_f_pointer(msh_Cptr, msh)

      stats%Flop_C_Extract = 0
      stats%Time_C_Extract = 0

      idx_row = sum(rowidx)
      allocate (allrows1(idx_row))
      allrows1 = allrows
      idx_col = sum(colidx)
      allocate (allcols1(idx_col))
      allcols1 = allcols
      allocate (pgidx1(Ninter))
      pgidx1 = pgidx + 1

      call BPACK_ExtractElement(bmat, option, msh, stats, ptree, Ninter, allrows1, allcols1, alldat_loc, rowidx, colidx, pgidx1, Npmap, pmaps)

      deallocate (allrows1)
      deallocate (allcols1)
      deallocate (pgidx1)

      t2 = MPI_Wtime()

      stats%Time_C_Extract = stats%Time_C_Extract + t2 - t1
      stats%Flop_C_Extract = stats%Flop_C_Extract + stats%Flop_Tmp

   end subroutine C_BPACK_ExtractElement

!>**** C interface of parallel extraction of a list of intersections from a Bmat matrix built on a subset of the caller's ranks
   !> The arguments as in C_BPACK_ExtractElement (a call of the block extraction callback with elem_extract=1, each
   !> intersection owned by one rank), collective over the caller's process tree ptree_caller_Cptr; bmat_Cptr,
   !> option_Cptr, msh_Cptr, stats_Cptr and ptree_Cptr are the source matrix's, null on the caller's ranks outside it
   !> (BPACK_ExtractElement_Bridge)
   subroutine C_BPACK_ExtractElement_Bridge(bmat_Cptr, option_Cptr, msh_Cptr, stats_Cptr, ptree_Cptr, ptree_caller_Cptr, Ninter, Nallrows, Nallcols, Nalldat_loc, allrows, allcols, alldat_loc, rowidx, colidx, pgidx, Npmap, pmaps) bind(c, name="c_bpack_extractelement_bridge_fortran")
      implicit none
      type(c_ptr), intent(in) :: bmat_Cptr
      type(c_ptr), intent(in) :: ptree_Cptr
      type(c_ptr), intent(in) :: option_Cptr
      type(c_ptr), intent(in) :: msh_Cptr
      type(c_ptr), intent(in) :: stats_Cptr
      type(c_ptr), intent(in) :: ptree_caller_Cptr

      type(Hoption), pointer::option
      type(Hstat), pointer::stats
      type(Bmatrix), pointer::bmat
      type(proctree), pointer::ptree, ptree_caller
      type(mesh), pointer::msh
      integer*8 Nalldat_loc
      integer Nallrows, Nallcols
      integer:: allrows(Nallrows), allcols(Nallcols)
      integer, allocatable:: pgidx1(:)
      integer:: Ninter
      DT,target::alldat_loc(Nalldat_loc)
      integer::colidx(Ninter), rowidx(Ninter), pgidx(Ninter)
      integer::Npmap, pmaps(Npmap, 3)
      real(kind=8) t1, t2

      t1 = MPI_Wtime()

      nullify (bmat, option, stats, ptree, msh)
      if (c_associated(bmat_Cptr)) then
         call c_f_pointer(bmat_Cptr, bmat)
         call c_f_pointer(option_Cptr, option)
         call c_f_pointer(stats_Cptr, stats)
         call c_f_pointer(ptree_Cptr, ptree)
         call c_f_pointer(msh_Cptr, msh)
         stats%Flop_C_Extract = 0
         stats%Time_C_Extract = 0
      endif
      call c_f_pointer(ptree_caller_Cptr, ptree_caller)

      allocate (pgidx1(Ninter))
      pgidx1 = pgidx + 1

      call BPACK_ExtractElement_Bridge(bmat, option, msh, stats, ptree, ptree_caller, Ninter, allrows, allcols, alldat_loc, rowidx, colidx, pgidx1, Npmap, pmaps)

      deallocate (pgidx1)

      t2 = MPI_Wtime()

      if (associated(stats)) then
         stats%Time_C_Extract = stats%Time_C_Extract + t2 - t1
         stats%Flop_C_Extract = stats%Flop_C_Extract + stats%Flop_Tmp
      endif

   end subroutine C_BPACK_ExtractElement_Bridge

!>**** C interface of BPACK-vector multiplication
   !> @param xin: input vector
   !> @param Ninloc: size of local input vectors
   !> @param xout: output vector
   !> @param Noutloc: size of local output vectors
   !> @param Ncol: number of vectors
   !> @param bmat_Cptr: the structure containing BPACK
   !> @param option_Cptr: the structure containing option
   !> @param stats_Cptr: the structure containing statistics
   !> @param ptree_Cptr: the structure containing process tree
   !> @param trans: 'N', 'C' or 'T'
   subroutine C_BPACK_Mult(trans, xin, xout, Ninloc, Noutloc, Ncol, bmat_Cptr, option_Cptr, stats_Cptr, ptree_Cptr) bind(c, name="c_bpack_mult_fortran")
      implicit none
      real(kind=8) t1, t2
      integer Ninloc, Noutloc, Ncol
      DT::xin(Ninloc, Ncol), xout(Noutloc, Ncol)

      character(kind=c_char, len=1) :: trans(*)
      type(c_ptr), intent(in) :: bmat_Cptr
      type(c_ptr), intent(in) :: ptree_Cptr
      type(c_ptr), intent(in) :: option_Cptr
      type(c_ptr), intent(in) :: stats_Cptr

      integer strlen
      character(len=:), allocatable :: str
      type(Hoption), pointer::option
      type(Hstat), pointer::stats
      type(Bmatrix), pointer::bmat
      type(proctree), pointer::ptree

      real(kind=8)::tmpnorm,vtmp
      integer ierr

      t1 = MPI_Wtime()

      strlen = 1
      ! do while(trans(strlen) /= c_null_char)
      ! strlen = strlen + 1
      ! enddo
      ! strlen = strlen -1
      allocate (character(len=strlen) :: str)
      str = transfer(trans(1:strlen), str)

      call c_f_pointer(bmat_Cptr, bmat)

      call c_f_pointer(option_Cptr, option)
      call c_f_pointer(stats_Cptr, stats)
      call c_f_pointer(ptree_Cptr, ptree)

      !>**** format 7 (H2): applied by the C++ wrapper, as when a C++ caller
      !> reaches it directly, so the stats below are left to that path too
      if (option%format == H2) then
         call c_bpack_h2_mult(trans, xin, xout, Ninloc, Noutloc, Ncol, bmat_Cptr, option_Cptr, stats_Cptr, ptree_Cptr)
         return
      endif

      stats%Flop_C_Mult = 0
      stats%Time_C_Mult = 0
      stats%Time_C_Mult_Wrapper = 0
      stats%Time_C_Mult_Block = 0
      stats%Time_C_Mult_Init = 0
      stats%Time_C_Mult_Right = 0
      stats%Time_C_Mult_All2All = 0
      stats%Time_C_Mult_Middle = 0
      stats%Time_C_Mult_Left = 0
      stats%Time_C_Mult_Cleanup = 0
      stats%Time_C_Mult_RedistIn = 0
      stats%Time_C_Mult_RedistOut = 0
      stats%Time_C_Mult_Level = 0
      stats%Time_C_Mult_TransPlan = 0
      stats%Time_C_Mult_RedistSelf = 0
      stats%Time_C_Mult_RedistPack = 0
      stats%Time_C_Mult_RedistMPI = 0
      stats%Time_C_Mult_RedistUnpack = 0
      stats%Time_C_Mult_RedistSetup = 0
      stats%Time_C_Mult_RedistSetupLocal = 0
      stats%Time_C_Mult_RedistAlloc = 0
      stats%Time_C_Mult_RedistFree = 0
      stats%Time_C_Mult_RedistTotal = 0
      stats%Time_C_Mult_Pack = 0
      stats%Time_C_Mult_Full = 0
      stats%Time_C_Mult_Unpack = 0
      stats%Time_C_Mult_Final = 0
      stats%Time_C_Mult_Reshape = 0
      stats%Time_C_Mult_Gemm = 0
      stats%Time_C_Mult_Reshape_Init = 0
      stats%Time_C_Mult_Reshape_Right = 0
      stats%Time_C_Mult_Reshape_Middle = 0
      stats%Time_C_Mult_Reshape_Left = 0
      stats%Time_C_Mult_Reshape_Final = 0
      stats%Time_C_Mult_FFT_Total = 0
      stats%Time_C_Mult_FFT_Check = 0
      stats%Time_C_Mult_FFT_Apply = 0
      stats%Time_C_Mult_FFT_Alloc = 0
      stats%Time_C_Mult_FFT_Input = 0
      stats%Time_C_Mult_FFT_Forward = 0
      stats%Time_C_Mult_FFT_Multiply = 0
      stats%Time_C_Mult_FFT_Backward = 0
      stats%Time_C_Mult_FFT_Output = 0

      ! if(ptree%MyID==Main_ID .and. option%verbosity>=0)write(*,*) "Multiply ......"

      call assert(Noutloc == Ninloc, "not square Z")
      call BPACK_Mult(trim(str), Noutloc, Ncol, xin, xout, bmat, ptree, option, stats)
      ! need to use another Flop counter for this operation in future

      ! if(ptree%MyID==Main_ID .and. option%verbosity>=0)write(*,*) "Multiply finished"
      ! if(ptree%MyID==Main_ID .and. option%verbosity>=0)write(*,*) "    "

      t2 = MPI_Wtime()

      stats%Time_C_Mult_Wrapper = stats%Time_C_Mult_Wrapper + t2 - t1
      stats%Time_C_Mult = stats%Time_C_Mult + t2 - t1
      stats%Flop_C_Mult = stats%Flop_C_Mult + stats%Flop_Tmp

      if(option%verbosity >=2)then
         tmpnorm = (fnorm(xin,Ninloc,Ncol))**2d0
         vtmp = tmpnorm
         call MPI_ALLREDUCE(vtmp, tmpnorm, 1, MPI_DOUBLE_PRECISION, MPI_SUM, ptree%Comm, ierr)
         if(ptree%MyID==0)write(*,*)'norm xin',tmpnorm
         tmpnorm = (fnorm(xout,Noutloc,Ncol))**2d0
         vtmp = tmpnorm
         call MPI_ALLREDUCE(vtmp, tmpnorm, 1, MPI_DOUBLE_PRECISION, MPI_SUM, ptree%Comm, ierr)
         if(ptree%MyID==0)write(*,*)'norm xout',tmpnorm
      endif


      ! write(*,*)t2-t1
      deallocate (str)
   end subroutine C_BPACK_Mult




!>**** C interface of BPACK_MD_Mult for BPACK_MD-vector multiply
   !> @param Ndim: dimensionality of the kernel
   !> @param xin: input vector
   !> @param Ninloc: size of local input vectors
   !> @param xout: output vector
   !> @param Noutloc: size of local output vectors
   !> @param Ncol: number of vectors
   !> @param bmat_Cptr: the structure containing BPACK
   !> @param option_Cptr: the structure containing option
   !> @param stats_Cptr: the structure containing statistics
   !> @param ptree_Cptr: the structure containing process tree
   !> @param msh_Cptr: the structure containing points and ordering information
   !> @param trans: 'N', 'C' or 'T'
   subroutine C_BPACK_MD_Mult(Ndim,trans, xin, xout, Ninloc, Noutloc, Ncol, bmat_Cptr, option_Cptr, stats_Cptr, ptree_Cptr, msh_Cptr) bind(c, name="c_bpack_md_mult")
      implicit none
      real(kind=8) t1, t2
      integer Ndim
      integer Ninloc(Ndim), Noutloc(Ndim), Ncol
      DT::xin(product(Ninloc), Ncol), xout(product(Noutloc), Ncol)
      real(kind=8)::tmpnorm,vtmp
      integer ierr

      character(kind=c_char, len=1) :: trans(*)
      type(c_ptr), intent(in) :: bmat_Cptr
      type(c_ptr), intent(in) :: ptree_Cptr
      type(c_ptr), intent(in) :: option_Cptr
      type(c_ptr), intent(in) :: stats_Cptr
      type(c_ptr) :: msh_Cptr

      integer strlen
      character(len=:), allocatable :: str
      type(Hoption), pointer::option
      type(Hstat), pointer::stats
      type(Bmatrix), pointer::bmat
      type(proctree), pointer::ptree
      type(mesh), pointer::msh(:)

      t1 = MPI_Wtime()

      strlen = 1
      ! do while(trans(strlen) /= c_null_char)
      ! strlen = strlen + 1
      ! enddo
      ! strlen = strlen -1
      allocate (character(len=strlen) :: str)
      str = transfer(trans(1:strlen), str)

      call c_f_pointer(bmat_Cptr, bmat)

      call c_f_pointer(option_Cptr, option)
      call c_f_pointer(stats_Cptr, stats)
      call c_f_pointer(ptree_Cptr, ptree)
      call c_f_pointer(msh_Cptr, msh, [Ndim])

      stats%Flop_C_Mult = 0
      stats%Time_C_Mult = 0
      stats%Time_C_Mult_Wrapper = 0
      stats%Time_C_Mult_Block = 0
      stats%Time_C_Mult_FullBlock = 0
      stats%Time_C_Mult_Init = 0
      stats%Time_C_Mult_Right = 0
      stats%Time_C_Mult_All2All = 0
      stats%Time_C_Mult_Middle = 0
      stats%Time_C_Mult_Left = 0
      stats%Time_C_Mult_Cleanup = 0
      stats%Time_C_Mult_RedistIn = 0
      stats%Time_C_Mult_RedistOut = 0
      stats%Time_C_Mult_Level = 0
      stats%Time_C_Mult_TransPlan = 0
      stats%Time_C_Mult_RedistSelf = 0
      stats%Time_C_Mult_RedistPack = 0
      stats%Time_C_Mult_RedistMPI = 0
      stats%Time_C_Mult_RedistUnpack = 0
      stats%Time_C_Mult_RedistSetup = 0
      stats%Time_C_Mult_RedistSetupLocal = 0
      stats%Time_C_Mult_RedistAlloc = 0
      stats%Time_C_Mult_RedistFree = 0
      stats%Time_C_Mult_RedistTotal = 0
      stats%Time_C_Mult_Pack = 0
      stats%Time_C_Mult_Full = 0
      stats%Time_C_Mult_Unpack = 0
      stats%Time_C_Mult_Final = 0
      stats%Time_C_Mult_Reshape = 0
      stats%Time_C_Mult_Gemm = 0
      stats%Time_C_Mult_Reshape_Init = 0
      stats%Time_C_Mult_Reshape_Right = 0
      stats%Time_C_Mult_Reshape_Middle = 0
      stats%Time_C_Mult_Reshape_Left = 0
      stats%Time_C_Mult_Reshape_Final = 0
      stats%Time_C_Mult_FFT_Total = 0
      stats%Time_C_Mult_FFT_Check = 0
      stats%Time_C_Mult_FFT_Apply = 0
      stats%Time_C_Mult_FFT_Alloc = 0
      stats%Time_C_Mult_FFT_Input = 0
      stats%Time_C_Mult_FFT_Forward = 0
      stats%Time_C_Mult_FFT_Multiply = 0
      stats%Time_C_Mult_FFT_Backward = 0
      stats%Time_C_Mult_FFT_Output = 0

      ! if(ptree%MyID==Main_ID .and. option%verbosity>=0)write(*,*) "Multiply ......"

      call assert(ALL(Noutloc == Ninloc), "not square Z")
      call BPACK_MD_Mult(Ndim, trim(str), Noutloc, Ncol, xin, xout, bmat, ptree, option, stats, msh)

      if(option%verbosity >=2)then
         tmpnorm = (fnorm(xin,product(Ninloc),Ncol))**2d0
         vtmp=tmpnorm
         call MPI_ALLREDUCE(vtmp, tmpnorm, 1, MPI_DOUBLE_PRECISION, MPI_SUM, ptree%Comm, ierr)
         if(ptree%MyID==0)write(*,*)'norm xin',tmpnorm
         tmpnorm = (fnorm(xout,product(Noutloc),Ncol))**2d0
         vtmp = tmpnorm
         call MPI_ALLREDUCE(vtmp, tmpnorm, 1, MPI_DOUBLE_PRECISION, MPI_SUM, ptree%Comm, ierr)
         if(ptree%MyID==0)write(*,*)'norm xout',tmpnorm
      endif

      ! need to use another Flop counter for this operation in future

      ! if(ptree%MyID==Main_ID .and. option%verbosity>=0)write(*,*) "Multiply finished"
      ! if(ptree%MyID==Main_ID .and. option%verbosity>=0)write(*,*) "    "

      t2 = MPI_Wtime()

      stats%Time_C_Mult_Wrapper = stats%Time_C_Mult_Wrapper + t2 - t1
      stats%Time_C_Mult = stats%Time_C_Mult + t2 - t1
      stats%Flop_C_Mult = stats%Flop_C_Mult + stats%Flop_Tmp

      ! write(*,*)t2-t1
      deallocate (str)
   end subroutine C_BPACK_MD_Mult



!>**** C interface of BPACK(inverse)-vector multiplication
   !> @param xin: input vector
   !> @param Ninloc: size of local input vectors
   !> @param xout: output vector
   !> @param Noutloc: size of local output vectors
   !> @param Ncol: number of vectors
   !> @param bmat_Cptr: the structure containing BPACK
   !> @param option_Cptr: the structure containing option
   !> @param stats_Cptr: the structure containing statistics
   !> @param ptree_Cptr: the structure containing process tree
   !> @param trans: 'C', 'T' or 'N'
   subroutine C_BPACK_Inv_Mult(trans, xin, xout, Ninloc, Noutloc, Ncol, bmat_Cptr, option_Cptr, stats_Cptr, ptree_Cptr) bind(c, name="c_bpack_inv_mult_fortran")
      implicit none
      real(kind=8) t1, t2
      integer Ninloc, Noutloc, Ncol
      DT::xin(Ninloc, Ncol), xout(Noutloc, Ncol)

      character(kind=c_char, len=1) :: trans(*)
      type(c_ptr), intent(in) :: bmat_Cptr
      type(c_ptr), intent(in) :: ptree_Cptr
      type(c_ptr), intent(in) :: option_Cptr
      type(c_ptr), intent(in) :: stats_Cptr

      integer strlen
      character(len=:), allocatable :: str
      type(Hoption), pointer::option
      type(Hstat), pointer::stats
      type(Bmatrix), pointer::bmat

      type(proctree), pointer::ptree

      t1 = MPI_Wtime()

      strlen = 1
      ! do while(trans(strlen) /= c_null_char)
      ! strlen = strlen + 1
      ! enddo
      ! strlen = strlen -1
      allocate (character(len=strlen) :: str)
      str = transfer(trans(1:strlen), str)

      call c_f_pointer(bmat_Cptr, bmat)

      call c_f_pointer(option_Cptr, option)
      call c_f_pointer(stats_Cptr, stats)
      call c_f_pointer(ptree_Cptr, ptree)

      !>**** format 7 (H2): applied by the C++ wrapper, as when a C++ caller
      !> reaches it directly, so the stats below are left to that path too
      if (option%format == H2) then
         call c_bpack_h2_inv_mult(trans, xin, xout, Ninloc, Noutloc, Ncol, bmat_Cptr, option_Cptr, stats_Cptr, ptree_Cptr)
         return
      endif

      stats%Flop_C_Mult = 0
      stats%Time_C_Mult = 0
      stats%Time_C_Mult_Wrapper = 0
      stats%Time_C_Mult_Block = 0
      stats%Time_C_Mult_Init = 0
      stats%Time_C_Mult_Right = 0
      stats%Time_C_Mult_All2All = 0
      stats%Time_C_Mult_Middle = 0
      stats%Time_C_Mult_Left = 0
      stats%Time_C_Mult_Cleanup = 0
      stats%Time_C_Mult_RedistIn = 0
      stats%Time_C_Mult_RedistOut = 0
      stats%Time_C_Mult_Level = 0
      stats%Time_C_Mult_TransPlan = 0
      stats%Time_C_Mult_RedistSelf = 0
      stats%Time_C_Mult_RedistPack = 0
      stats%Time_C_Mult_RedistMPI = 0
      stats%Time_C_Mult_RedistUnpack = 0
      stats%Time_C_Mult_RedistSetup = 0
      stats%Time_C_Mult_RedistSetupLocal = 0
      stats%Time_C_Mult_RedistAlloc = 0
      stats%Time_C_Mult_RedistFree = 0
      stats%Time_C_Mult_RedistTotal = 0
      stats%Time_C_Mult_Pack = 0
      stats%Time_C_Mult_Full = 0
      stats%Time_C_Mult_Unpack = 0
      stats%Time_C_Mult_Final = 0
      stats%Time_C_Mult_Reshape = 0
      stats%Time_C_Mult_Gemm = 0
      stats%Time_C_Mult_Reshape_Init = 0
      stats%Time_C_Mult_Reshape_Right = 0
      stats%Time_C_Mult_Reshape_Middle = 0
      stats%Time_C_Mult_Reshape_Left = 0
      stats%Time_C_Mult_Reshape_Final = 0
      stats%Time_C_Mult_FFT_Total = 0
      stats%Time_C_Mult_FFT_Check = 0
      stats%Time_C_Mult_FFT_Apply = 0
      stats%Time_C_Mult_FFT_Alloc = 0
      stats%Time_C_Mult_FFT_Input = 0
      stats%Time_C_Mult_FFT_Forward = 0
      stats%Time_C_Mult_FFT_Multiply = 0
      stats%Time_C_Mult_FFT_Backward = 0
      stats%Time_C_Mult_FFT_Output = 0

      ! if(ptree%MyID==Main_ID .and. option%verbosity>=0)write(*,*) "Multiply ......"

      call assert(Noutloc == Ninloc, "not square Z")
      call BPACK_Inv_Mult(trim(str), Noutloc, Ncol, xin, xout, bmat, ptree, option, stats)
      ! need to use another Flop counter for this operation in future

      ! if(ptree%MyID==Main_ID .and. option%verbosity>=0)write(*,*) "Multiply finished"
      ! if(ptree%MyID==Main_ID .and. option%verbosity>=0)write(*,*) "    "

      t2 = MPI_Wtime()

      stats%Time_C_Mult_Wrapper = stats%Time_C_Mult_Wrapper + t2 - t1
      stats%Time_C_Mult = stats%Time_C_Mult + t2 - t1
      stats%Flop_C_Mult = stats%Flop_C_Mult + stats%Flop_Tmp

      ! write(*,*)t2-t1
      deallocate (str)
   end subroutine C_BPACK_Inv_Mult

!>**** C interface of deleting statistics
   !> @param stats_Cptr: the structure containing statistics
   subroutine C_BPACK_Deletestats(stats_Cptr) bind(c, name="c_bpack_deletestats")
      implicit none
      type(c_ptr), intent(inout) :: stats_Cptr
      type(Hstat), pointer::stats

      call c_f_pointer(stats_Cptr, stats)
      call delete_Hstat(stats)
      deallocate (stats)
      stats_Cptr = c_null_ptr

   end subroutine C_BPACK_Deletestats

!>**** C interface of deleting process tree
   !> @param ptree_Cptr: the structure containing process tree
   subroutine C_BPACK_Deleteproctree(ptree_Cptr) bind(c, name="c_bpack_deleteproctree")
      implicit none
      type(c_ptr), intent(inout) :: ptree_Cptr
      type(proctree), pointer::ptree

      call c_f_pointer(ptree_Cptr, ptree)
      call delete_proctree(ptree)
      deallocate (ptree)
      ptree_Cptr = c_null_ptr

   end subroutine C_BPACK_Deleteproctree

!>**** C interface of deleting mesh
   !> @param msh_Cptr: the structure containing mesh
   subroutine C_BPACK_Deletemesh(msh_Cptr) bind(c, name="c_bpack_deletemesh")
      implicit none
      type(c_ptr), intent(inout) :: msh_Cptr
      type(mesh), pointer::msh

      call c_f_pointer(msh_Cptr, msh)
      call delete_mesh(msh)
      deallocate (msh)
      msh_Cptr = c_null_ptr

   end subroutine C_BPACK_Deletemesh


!>**** C interface of deleting mesh
   !> @param Ndim: dimensionality of the kernel
   !> @param msh_Cptr: the structure containing mesh
   subroutine C_BPACK_MD_Deletemesh(Ndim, msh_Cptr) bind(c, name="c_bpack_md_deletemesh")
      implicit none
      type(c_ptr), intent(inout) :: msh_Cptr
      type(mesh), pointer::msh(:)
      integer :: Ndim, dim_i

      call c_f_pointer(msh_Cptr, msh, [Ndim])

      do dim_i=1,Ndim
         call delete_mesh(msh(dim_i))
      enddo
      deallocate (msh)
      msh_Cptr = c_null_ptr

   end subroutine C_BPACK_MD_Deletemesh



!>**** C interface of deleting kernelquant
   !> @param ker_Cptr: the structure containing kernelquant
   subroutine C_BPACK_Deletekernelquant(ker_Cptr) bind(c, name="c_bpack_deletekernelquant")
      implicit none
      type(c_ptr), intent(inout) :: ker_Cptr
      type(kernelquant), pointer::ker

      call c_f_pointer(ker_Cptr, ker)
      call delete_kernelquant(ker)
      deallocate (ker)
      ker_Cptr = c_null_ptr

   end subroutine C_BPACK_Deletekernelquant

!>**** C interface of deleting HOBF
   !> @param bmat_Cptr: the structure containing the hierarchical matrix
   subroutine C_BPACK_Delete(bmat_Cptr) bind(c, name="c_bpack_delete")
      implicit none
      type(c_ptr), intent(inout) :: bmat_Cptr
      type(Bmatrix), pointer::bmat

      call c_f_pointer(bmat_Cptr, bmat)
      if (c_associated(bmat%h2)) then
         call c_bpack_h2_delete(bmat%h2)
         deallocate(bmat)
         bmat_Cptr = c_null_ptr
         return
      end if
      if (c_associated(bmat%dist64)) then
         call c_bpack_dist64_delete(bmat%dist64)
         bmat%dist64 = c_null_ptr
      end if
      call BPACK_delete(bmat)
      deallocate (bmat)
      bmat_Cptr = c_null_ptr

   end subroutine C_BPACK_Delete

!>**** C interface of deleting a BF
   !> @param bf_Cptr: the structure containing BF
   subroutine C_BF_DeleteBF(bf_Cptr) bind(c, name="c_bf_deletebf")
      implicit none
      type(c_ptr), intent(inout) :: bf_Cptr
      type(matrixblock), pointer::blocks

      call c_f_pointer(bf_Cptr, blocks)
      !>**** the device copy goes with it (keyed on its address, which a later
      !> block may reuse); nothing to do when it never had one
      if (BPACK_gpu_available()) call c_bf_gpu_release(bf_Cptr)
      call BF_delete(blocks, 1)
      deallocate (blocks)
      bf_Cptr = c_null_ptr
   end subroutine C_BF_DeleteBF

!>**** Delete a BP handle and its callback storage (safe for a null handle).
   !> Release msh/ker separately with C_BPACK_Deletemesh/Deletekernelquant.
   !> Do not use the associated ker for callbacks after deleting this BP.
   subroutine C_BP_Delete(bp_Cptr) bind(c, name="c_bp_delete")
      implicit none
      type(c_ptr), intent(inout) :: bp_Cptr
      type(C_BP_handle), pointer :: handle
      if (.not. c_associated(bp_Cptr)) return
      call c_f_pointer(bp_Cptr, handle)
      call BP_Delete(handle%BP)
      deallocate(handle)
      bp_Cptr = c_null_ptr
   end subroutine C_BP_Delete

!>**** C interface of deleting Hoption
   !> @param option_Cptr: the structure containing Hoption
   subroutine C_BPACK_Deleteoption(option_Cptr) bind(c, name="c_bpack_deleteoption")
      implicit none
      type(c_ptr), intent(inout) :: option_Cptr
      type(Hoption), pointer::option

      call c_f_pointer(option_Cptr, option)
      deallocate (option)
      option_Cptr = c_null_ptr

   end subroutine C_BPACK_Deleteoption

!>**** C interface of getting the version number of ButterflyPACK
!> @param v_major: major version number
!> @param v_minor: minor version number
!> @param v_bugfix: bugfix version number
   subroutine C_BPACK_GetVersionNumber(v_major, v_minor, v_bugfix) bind(c, name="c_bpack_getversionnumber")
      implicit none
      integer::v_major, v_minor, v_bugfix

      call BPACK_GetVersionNumber(v_major, v_minor, v_bugfix)

   end subroutine C_BPACK_GetVersionNumber

!>**** C interface of converting the tree index to the index in one of its two child trees
!> @param idx_merge: node number in the parent tree
!> @param idx_child: node number in one of the two child trees
   subroutine C_BPACK_TreeIndex_Merged2Child(idx_merge, idx_child) bind(c, name="c_bpack_treeindex_merged2child")
      implicit none
      integer idx_merge, idx_child ! node index in the merged and child tree
      integer level, nth  ! level and the order on that level in the merged tree
      integer level_c, nth_c ! level and the order on that level in the child tree
      integer l_or_r ! 1: left 0: right
      level = GetTreelevel(idx_merge) - 1
      call assert(level >= 1, 'cannot convert the root node')

      level_c = level - 1
      nth = idx_merge - 2**level + 1
      nth_c = nth
      l_or_r = 1
      if (nth_c > 2**(level - 1)) then
         nth_c = nth_c - 2**(level - 1) ! this is an index in the right child tree
         l_or_r = 0
      endif

      idx_child = 2**level_c + nth_c - 1
      if (l_or_r == 0) idx_child = -idx_child

   end subroutine C_BPACK_TreeIndex_Merged2Child






!>**** C interface of BPACK log-determinant
   !> @param phase: sign of determinant
   !> @param logabsdet: log of magnitude of determinant
   !> @param bmat_Cptr: the structure containing BPACK
   !> @param option_Cptr: the structure containing option
   subroutine C_BPACK_Logdet(phase, logabsdet, option_Cptr, bmat_Cptr) bind(c, name="c_bpack_logdet_fortran")
      implicit none
      DTR:: logabsdet
      DT:: phase
      type(c_ptr), intent(in) :: bmat_Cptr
      type(c_ptr), intent(in) :: option_Cptr
      type(Bmatrix), pointer::bmat
      type(Hoption), pointer::option

      call c_f_pointer(option_Cptr, option)
      call c_f_pointer(bmat_Cptr, bmat)

      select case (option%format)
      case (HODLR)
         phase = bmat%ho_bf%phase
         logabsdet = bmat%ho_bf%logabsdet
      case (HMAT,BLR)
         phase = bmat%h_mat%phase
         logabsdet = bmat%h_mat%logabsdet
      case (HSS)
            write(*,*)"HSS not yet implemented in C_BPACK_Logdet"
            stop
      end select

   end subroutine C_BPACK_Logdet



end module BPACK_wrapper

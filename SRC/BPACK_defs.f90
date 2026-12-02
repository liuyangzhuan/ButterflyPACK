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
!> @file BPACK_defs.f90
!> @brief This file defines all data types, variables and constants used in ButterflyPACK


#include "ButterflyPACK_config.fi"

module BPACK_DEFS

#ifdef MPIMODULE
#ifdef HAVE_MPI
    use MPI
#endif
    use iso_c_binding
#ifdef HAVE_ZFP
    use zfp
#endif
#if __GNUC__ < 5
#else
    use ieee_arithmetic
#endif
    use BPACK_linkedlist
    implicit none
#else


    use iso_c_binding
#ifdef HAVE_ZFP
    use zfp
#endif
#if __GNUC__ < 5
#else
    use ieee_arithmetic
#endif
    use BPACK_linkedlist
    implicit none
#ifdef HAVE_MPI
    INCLUDE 'mpif.h'
#endif
#endif

#ifndef HAVE_MPI
    INCLUDE "mpi_dummy.fi"
#endif


    !>**** the version numbers are automatically replaced with those defined in CMakeList.txt
    integer, parameter:: BPACK_MAJOR_VERSION = 5
    integer, parameter:: BPACK_MINOR_VERSION = 0
    integer, parameter:: BPACK_PATCH_VERSION = 0


    !>**** scalapack parameters
    integer,parameter:: BLOCK_CYCLIC_2D=1, CSRC_=8, CTXT_=2, DLEN_=9, DTYPE_=1,lld_=9, mb_=5, m_=3, nb_=6, n_=4, rsrc_=7


    !>**** common parameters
#if defined(PGI) || defined(CRAY)
    integer, external :: iargc
#endif
    real(kind=8), parameter :: BPACK_pi = 4d0*atan(1d0)
    complex(kind=8), parameter :: BPACK_junit = (0d0, 1d0)
    real(kind=8), parameter :: BPACK_Bigvalue = 1d300
    integer, parameter :: BPACK_BigINT = 2147483647
    real(kind=8), parameter:: BPACK_SafeUnderflow = 1D-30
    real(kind=8), parameter:: BPACK_SafeEps = 1D-14
    ! real(kind=8), parameter:: BPACK_Jitter = 1D-5
    DT, parameter :: BPACK_cone = 1d0
    DT, parameter :: BPACK_czero = 0d0
    integer, parameter :: Main_ID = 0 !< Head MPI rank
    integer, parameter :: nbslpk = 32 !< blacs/scalapack block size
    integer, parameter :: Rows_per_processor = 1 !< depreciated
    integer, parameter :: MPI_Header = 11 !< number of integers in the MPI header
    integer, parameter :: INDEX_Header = 4 !< number of integers in header of Butterfly_index_MPI
    integer, parameter :: vec_oversample = 5 !< number of extra vectors adding onto estimated rank in the randomized scheme
    integer, parameter:: msg_chunk = 100000 !< used to determine message tag and hence the massage size
    integer, parameter:: Ndim_max = 100 !< maximum dimension of the inputs
    integer, parameter:: Nsample_min_MD = 4 !< minimum number of subsamples in MD construction, useful whenrank at previous level or leaf size is too small

    !>**** parameters for CEM
    real(kind=8), parameter :: BPACK_cd = 299792458d0 !< free-space speed of light
    real(kind=8), parameter :: BPACK_eps0 = 1d7/(4d0*BPACK_pi*BPACK_cd**2) !< free-space permittivity
    real(kind=8), parameter :: BPACK_mu0 = BPACK_pi*4d-7 !< free-space permeability
    real(kind=8), parameter :: BPACK_gamma = 1.781072418d0 !< BPACK_gamma constant
    real(kind=8), parameter :: BPACK_impedence0 = sqrt(BPACK_mu0/BPACK_eps0) !< free-space wave impedance

    !>**** solver parameters
    integer, parameter:: DIRECT = 1         !< use factored BPACK as direct solver
    integer, parameter:: NOPRECON = 2  !< use compressed BPACK as fast matvec
    integer, parameter:: BPACKPRECON = 3        !< use factored BPACK as preconditioner

    integer, parameter:: LplusMax = 15

    integer, parameter:: HODLR = 1  !< use hodlr/hodbf solver
    integer, parameter:: HMAT = 2  !< use H matrix (lr/bf) solver
    integer, parameter:: HSS = 3  !< use hss_bf/shnbf solver
    integer, parameter:: HSS_MD = 4  !< use hss_bf_md/shn_bf_md solver
    integer, parameter:: BLR = 5  !< use single-level matrix (lr/bf) solver
    integer, parameter:: HTENSOR = 6  !< use H tensor (lr/bf) solver
    integer, parameter:: H2 = 7  !< use H2 matrix (lr) solver


    integer, parameter:: TFQMR = 1 !< use tfqmr
    integer, parameter:: GMRES = 2 !< use gmres
    integer, parameter:: IR = 3 !< use iterative refinement
    integer, parameter:: CG = 4 !< use preconditioned conjugate gradient

    !>**** construction parameters
    integer, parameter:: SVD = 1
    integer, parameter:: RRQR = 2
    integer, parameter:: ACA = 3
    integer, parameter:: BACA = 4
    integer, parameter:: BACANOVER = 5
    integer, parameter:: PS = 6
    integer, parameter:: ACANMERGE = 7
    integer, parameter:: NATURAL = 0  !< natural order
    integer, parameter:: CKD = 1  !< cartesian kd tree
    integer, parameter:: TM = 2   !< cobble-like ordering
    integer, parameter:: TM_GRAM = 3   !< gram distance-based cobble-like ordering, the behaviour is undefined if matrix is not SPD, HPD, general symmetric or general hermitian

    !>**** hierarchical process grid associated with one process node in the process tree (used for parallel recursive LR compression)
    type grid
        integer :: nsprow=0, nspcol=0 !< number of process rows/columns as square as possible, it's designed that nspcol>=nsprow
        integer :: hprow=-1, hpcol=-1 !< head process in the row/column process tree
        integer :: ctxt=-1 !< blacs context
        integer :: Comm = MPI_COMM_NULL !< MPI communicator for this grid
        integer :: gprow=-1, gpcol=-1 !< the group number in the row and column dimension, no longer needed once constructed
        type(grid), pointer::gdc(:) => null() ! pointer to its two children
    end type grid

    !>**** process groups/nodes in the process tree
    type procgroup
        integer :: nprow=0, npcol=0, nproc=0 !< number of processors and 2D grids
        integer :: head=-1, tail=-1 !< start and end process in the Comm of proctree
        integer :: ctxt=-1 !< blacs context
        integer :: ctxt1D=-1 !< blacs context 1D Row noncyclic (used to distribute from 2D grids to customized noncyclic 1D grid)
        integer :: ctxt1Dcol=-1 !< blacs context 1D Col noncyclic (used to pass into pgemr2df90, otherwise pgemr2d will create an internal 1D col grid, see http://www.netlib.org/scalapack/explore-html/dd/dcd/pdgemr_8c_source.html)
        integer :: ctxt_head=-1 !< blacs context only involving the head process (used to gather and broadcast)
        integer :: Comm = MPI_COMM_NULL  !< MPI communicator for all processes in this node
        ! type(grid),pointer::gd=>null() ! the hierarchical process grid structure associated with each process group
    end type procgroup

    !>**** binary process tree
    type proctree
        integer:: nlevel=-1 !< number of tree levels
        integer :: Comm = MPI_COMM_NULL !< MPI communicator for all processes in this tree
        integer :: nproc = 0 !< # of processes in this tree
        integer :: MyID = 0 !< MPI Rank in Comm
        type(procgroup), allocatable::pgrp(:) !< tree nodes

        DT, allocatable:: send_buff_dat(:), recv_buff_dat(:) !< needs to be moved: communication buffers needed by Bplus_pack_unpack_for_MPI
    end type proctree

    !>**** data packet containing 3 integers and 1 DT
    type dat_pack
        integer::idx(3)
        DT::dat(1)
    end type dat_pack

    !>**** communication buffer for all to all communication
    type commquant1D
        integer:: offset=-1 !< offset in my local array
        integer:: size=0 !< size of the message along first dimension
        integer:: size_i=0 !< size of the message along first dimension
        integer:: active=0 !< whether this communication pair is active
        integer,allocatable:: offset_md(:) !< offset in my local array (tensor)
        integer,allocatable:: size_md(:) !< size of the message along first dimensions (tensor)
        DT, allocatable::dat(:, :) !< communication buffer
        integer, allocatable::dat_i(:, :) !< communication buffer
        type(dat_pack), allocatable::dat_pk(:, :) !< communication buffer
    end type commquant1D

    !>**** cached MD vector redistribution descriptors for one peer
    type vec_redist_peer_MD
        integer:: active=0
        integer:: nitem=0
        integer(kind=8):: payload_size_base=0_8
        integer, allocatable:: ll(:)
        integer, allocatable:: bb_loc(:)
        integer, allocatable:: offset_s(:,:)
        integer, allocatable:: offset_r(:,:)
        integer, allocatable:: sizen(:,:)
    end type vec_redist_peer_MD

    !>**** cached MD vector redistribution plan for one row/column and direction
    type vec_redist_plan_MD
        integer:: ready=0
        integer:: rowcol=-1
        integer:: one2all=-1
        integer:: level_s=-1
        integer:: level_e=-1
        integer:: Ndim=0
        integer:: nproc=0
        integer:: compact_slots=0
        integer:: round=0 !< D1: 0 = all slots, r>0 = only the slots streamed in round r
        type(vec_redist_peer_MD), allocatable:: send(:)
        type(vec_redist_peer_MD), allocatable:: recv(:)
    end type vec_redist_plan_MD

    !>**** cluster of points/indices
    type basisgroup
        integer:: head=-1 !< head index
        integer:: tail=-1 !< tail index
        ! integer level ! level of this cluster group
        real(kind=8):: radius = 0 !< geomerical radius of this group
        real(kind=8):: boundary(2) = 0 !< seperators used to split this group into children group
        real(kind=8), allocatable:: center(:) !< geometrical center of this group
        integer, allocatable:: nlist(:) !< list of nearfield groups
        integer::nn = 0 !< # of nearfield groups
    end type basisgroup

    !>**** near-interaction list
    type nil_MD
        integer, allocatable:: nlist(:,:) !< list of nearfield groups
        integer::nn = 0 !< # of nearfield groups
    end type nil_MD

    !>**** near-interaction list of all groups at one level
    type nil_onelevel_MD
        integer::len = 0 !< # length of the list
        type(nil_MD),allocatable::list(:) !< list of nlist for each group
    end type nil_onelevel_MD


    !>**** input and output vectors for applying a Bplus at one level
    type vectorsblock
        DT, allocatable :: vector(:, :)
    end type vectorsblock

    !>**** input and output vectors for applying a Bplus at all levels
    type vectorsblock_oneL
        type(vectorsblock), allocatable :: vs(:)
    end type vectorsblock_oneL

    !>**** local map from per-block MD vector slots to unique row/column-group slots
    type vec_redist_groupmap_MD
        integer:: nslot = 0
        integer:: nuniq = 0
        integer, allocatable:: slot_map(:)
        integer, allocatable:: owner_slot(:)
        !>**** D1 (slot streaming): the unique input slots of a level are gathered and
        ! applied in rounds so that only one round's vectors, and the receive staging that
        ! fills them, are live at a time. round(u) in 1..nround; nround==1 means off.
        integer:: nround = 1
        integer, allocatable:: round(:)
    end type vec_redist_groupmap_MD

    !>**** cached local MD MVP work vectors, used to avoid repeated allocation churn
    type vec_mvp_cache_MD
        integer:: ready = 0
        integer:: chara_code = 0
        integer:: level_s = -1
        integer:: level_e = -1
        integer:: Nrnd = -1
        integer:: Ndim = 0
        type(vectorsblock_oneL), pointer:: Vin_locs(:) => null()
        type(vectorsblock_oneL), pointer:: Vout_locs(:) => null()
    end type vec_mvp_cache_MD


    !>**** a vector used to extract one element of a butterfly
    type vectorset
        DT, allocatable :: vector(:)
    end type vectorset

    !>**** information used for one ACA iteration
    type acaquant
        integer M,N !< matrix dimensions
        integer:: header_m=0, header_n=0 !< matrix offsets
        DT, allocatable:: matU(:,:),matV(:,:)
        integer,allocatable:: select_column(:),select_row(:)
        DTR,allocatable:: Singular(:)
        logical:: finish=.False. !< finish flag
        real(kind=8):: normA=0,normUV=0
        integer,allocatable:: rows(:),columns(:)
        integer:: itr=0 !< iteration count
        integer:: rank=0 !< rank of the aca
        integer:: rank0=0 !< the first rank0 columns of matU don't count towards normA
        integer:: itrmax=0 !< max iteration count
    end type acaquant


    !>**** information used for one intervel of the tree-based approxy sampling
    type :: frame_t
    integer :: lo, hi
    integer :: nodeID
    integer :: m_pick
    real(kind=8) :: tol_run
    end type frame_t

    !>**** information used for the tree-based proxy sampling of one matrix
    type treesamplequant
        integer M,N !< matrix dimensions
        integer:: header_m=0, header_n=0 !< matrix offsets
        integer::leaf !< the level of the AVL tree below which m_pick will be reduced
        integer:: m_pick !< number of new proxies to pick per intervel
        integer:: nextra
        ! integer:: keeprefine !< whether to generate more samples
        type(TreeNode), pointer :: root_node => null() !< root node of the AVL tree
        type(frame_t), allocatable :: stack(:) !< the stack that keeps track of the tree traversal
        integer:: top=0 !< the current iterator for the stack
        integer:: tail=0 !< the current iterator for the stack
        integer, allocatable:: skel_rows(:), skel_cols(:) !< rows or columns to be skeletonized
        integer, allocatable:: proxies(:), skel_sofar(:) !< rows or columns that have been sampled so far
        integer, allocatable:: extra_offsets(:)
        integer, allocatable:: extra_skel(:)
        DT, allocatable:: extra_mats_interp(:,:)
        DT, allocatable:: mats_interp(:,:), Qs(:,:), mats(:,:) !< basis matrices and original matrices at the current stage
    end type treesamplequant

    !>**** one rank*rank butterfly block
    type butterflymatrix
        DT, pointer :: matrix(:, :)=> null() !< entries of the block
        ! integer::mdim,ndim         ! dimensions of the block
        type(list):: lst !< a list of intersection#s
        integer, allocatable::index(:, :) !< an array of intersection#s
        integer::ndim = 0 !< number of skeletons
        integer,allocatable ::dims_m(:), dims_n(:) !< dimensions of the rows and columns (used in BF_MD)
    end type butterflymatrix

    !>**** pooled storage for temporary butterfly vectors
    type butterfly_vec_pool_chunk
        DT, pointer :: data(:) => null()
        integer(kind=8) :: used = 0
        integer(kind=8) :: capacity = 0
    end type butterfly_vec_pool_chunk

    !>**** index set for one butterfly block
    type butterflyindex
        integer:: size !< length of array
        integer, allocatable :: array(:) !< skeleton columns or rows for one butterfly block
    end type butterflyindex

    !>**** keep track of skeleton columns and rows for one butterfly level
    type butterfly_skel
        integer:: nc = 0, nr = 0 !< # local block rows/columns
        integer:: idx_c = 0, idx_r = 0 !< column and row number of the first local block
        integer:: inc_c = 0, inc_r = 0 !< increment of local block row and columns
        type(butterflyindex), allocatable :: inds(:, :)
    end type butterfly_skel

    !>**** keep track of skeleton columns and rows for one butterfly level
    type butterfly_skel_MD
        integer, allocatable:: nc(:) !< # local block columns per dimension. L: 2^l.  L: 2^l. R: 2^(level_half-l)
        integer, allocatable:: nr(:) !< # local block rows per dimension. L: 2^(level_butterfly-level_half-l). R: 2^l
        integer, allocatable:: idx_c(:), idx_r(:) !< column and row number of the first local block
        integer, allocatable :: inc_c(:), inc_r(:) !< increment of local block row and columns
        type(butterflyindex), allocatable :: inds(:, :, :) !< L: sizes nr(1) * product(nc) * Ndim. !< R: sizes product(nr) * nc(1) * Ndim
    end type butterfly_skel_MD

    !>**** one interior factor
    type butterfly_kerl
        integer num_col !< # block columns
        integer num_row !< # block rows
        integer:: nc = 0, nr = 0 !< # local block rows/columns
        integer:: idx_c = 0, idx_r = 0 !< column and row number of the first local block
        integer:: inc_c = 0, inc_r = 0 !< increment of local block row and columns
        type(butterflymatrix), allocatable :: blocks(:, :)
        type(butterfly_vec_pool_chunk), allocatable :: vec_pool(:)
        integer :: vec_pool_nchunk = 0
        type(list):: lst!< a list of active blocks
        integer, allocatable::index(:, :) !< an array of id of active blocks
integer, allocatable::index_MD(:, :, :) !< an array of block offsets
    end type butterfly_kerl

    !>**** one interior factor at level l (L: l=1,level_butterflyL. R: l=1:level_butterflyR)
    type butterfly_kerl_MD
        integer, allocatable:: num_col(:) !< # block columns per dimension. L: 2^l.  L: 2^l. R: 2^(level_half-l+1)
        integer, allocatable:: num_row(:) !< # block rows per dimension. L: 2^(level_butterfly-level_half-l+1). R: 2^l
        integer, allocatable:: nc(:), nr(:) !< # local block rows/columns, should be the same as num_col and num_row
        integer, allocatable :: idx_c(:), idx_r(:) !< column and row number of the first local block
        integer, allocatable :: inc_c(:), inc_r(:) !< increment of local block row and columns
        type(butterflymatrix), allocatable :: blocks(:, :, :) !< L: sizes nr(1) * product(nc) * Ndim. !< R: sizes product(nr) * nc(1) * Ndim
        type(list):: lst!< a list of active blocks
        integer, allocatable::index(:, :, :) !< an array of id of active blocks
    end type butterfly_kerl_MD


    !>**** one outter most factor
    type butterfly_UV
        integer num_blk
        integer:: nblk_loc = 0 !< # local block rows/columns
        integer:: idx = 0 !< column or row number of the first local block
        integer:: inc = 0 !< increment of local block row or columns
        type(butterflymatrix), allocatable :: blocks(:)
    end type butterfly_UV

    !>**** one outter most factor
    type butterfly_UV_MD
        integer :: num_blk
        integer :: nblk_loc !< # local block rows/columns
        integer :: idx  !< column or row number of the first local block
        integer :: inc !< increment of local block row or columns
        type(butterflymatrix), allocatable :: blocks(:,:)
    end type butterfly_UV_MD


    !>**** a derived type containing an integer array
    type:: iarray
        integer:: num_nods = 0 !< length of the array
        integer:: idx = 0 !< user-defined index
        integer, allocatable::dat(:)
    contains
#ifdef HAVE_FINAL
        final :: iarray_finalizer
#endif
    end type iarray

    !>**** intersections of a block row and column
    type:: intersect
        integer::pg !< the index in the process group
        integer::idx
        integer::nc, nr
        integer::nr_loc
        integer, allocatable:: mmap(:) !< map based on masks from the nonzero rows to original rows
        integer, allocatable:: nmap(:) !< map based on masks from the nonzero columns to original columns
        integer, allocatable::masks(:,:) !< store mask of each entry that determine whether to skip the evaluation
        integer, allocatable::rows(:), cols(:) !< store indices in bmat or global list of intersections
        integer, allocatable::rows_loc(:) !< store indices in rows
        integer, allocatable::glo2loc(:) !< store index mapping from rows to rows_loc
        DT, pointer::dat(:, :) => null()
        DT, pointer::dat_loc(:, :) => null()
    end type intersect


    !>**** subtensor of a full tensor
    type:: intersect_MD
        integer::pg !< the index in the process group
        integer::idx
        integer,allocatable::idx_r_m(:),idx_c_m(:)
        integer::sender, receiver
        integer,allocatable::nc(:), nr(:)
        ! integer::nr_loc
        type(iarray), allocatable:: idxmap(:) !< map based on masks from the nonzero indices to original indices
        integer, allocatable::masks(:,:) !< store mask of each entry that determine whether to skip the evaluation
        type(iarray), allocatable::rows(:)  !< store indices in bmat or global list of intersections
        type(iarray), allocatable::cols(:)  !< store indices in bmat or global list of intersections
        ! integer, allocatable::rows_loc(:) !< store indices in rows
        ! integer, allocatable::glo2loc(:) !< store index mapping from rows to rows_loc
        DT, pointer::dat(:, :) => null() !< shape product(nr), product(nc)
        ! DT, pointer::dat_loc(:, :) => null()
    end type intersect_MD

    !>**** ZFP quantity (used for arrays of ZFP compressed data)
    type zfpquant
#ifdef HAVE_ZFP
        type(zFORp_stream) :: stream_r !< ZFP stream for the real part compression
        type(zFORp_stream) :: stream_i !< ZFP stream for the imaginary part compression
#endif
        character, allocatable :: buffer_r(:) !< ZFP buffer for the real part
        character, allocatable :: buffer_i(:) !< ZFP buffer for the imaginary part
    end type zfpquant

    !>**** A derived type to hold the TT or QTT decomposition
    type :: TTtype
    integer :: mpo =0                 ! whether this TT represents MPO or MPS
    integer :: d =1                    ! number of dimensions
    integer :: d_org = 1                ! number of original dimensions if this is QTT
    integer, allocatable :: n(:)    ! mode sizes
    integer, allocatable :: n_org(:)    ! mode sizes of the original tensor if this is QTT
    integer, allocatable :: m_n(:,:)  ! mode sizes if representing MPO
    integer, allocatable :: m_n_org(:,:)  ! mode sizes if representing MPO of a QTT
    integer, allocatable :: r(:)     ! TT ranks
    integer, allocatable :: psa(:)   ! prefix sums for core offsets
    DT,  allocatable :: core(:) ! the concatenated TT cores
    type(zfpquant):: coreZFP !< ZFP quantity for compressing the TT cores
    end type TTtype


    !>**** butterfly or LR structure
    type matrixblock
        integer pgno !< process group
        integer pgno_db !< process group when MPI count is doubled
        integer level !< level in BPACK
        integer col_group !< column group number
        integer row_group !< row group number
        integer style !< 1: full block 2: compressed block 4: hierarchical block
        integer:: is_transpose_view = 0 !< 1 when U/V alias a transposed sibling block
        integer, allocatable :: gpu_urow(:), gpu_vrow(:) !< HODLR GPU entry extraction (HODLR_gpu_fill_rows): the row of gpu_u, gpu_v holding each local row of U, V it reads (0: none)
        DT, allocatable :: gpu_u(:, :), gpu_v(:, :) !< HODLR GPU entry extraction: those rows of U, V, taken from the GPUs (the host copies stay unfilled)
        integer level_butterfly !< butterfly levels
        integer:: level_half = 0 !< the butterfly level where the row-wise and column-wise orderings meet
        integer:: rankmax=0 !< maximum butterfly ranks
        integer:: rankmin=BPACK_BigINT !< minimum butterfly ranks
        DTR:: logabsdet=0 !< store the value of logdet
        DT:: phase=1 !< store the sign of logdet
        integer dimension_rank !< estimated maximum rank
        integer M, N !< size of the block
        integer M_loc, N_loc !< local size of the block
        integer headm, headn !< header indices in row and column dimension
        integer, pointer:: M_p(:, :) => null() !< row sizes of all processes sharing this block
        integer, pointer:: N_p(:, :) => null() !< column sizes of all processes sharing this block
        integer, pointer:: ms(:) => null() !< sizes of accummulated local leaf row blocks
        integer, pointer:: ns(:) => null() !< sizes of accummulated local leaf column blocks
        DT, pointer :: fullmat(:, :) => null() !< full matrix entries
        type(zfpquant):: FullmatZFP !< ZFP quantity for compressing fullmat
        type(butterfly_UV) :: ButterflyU !< leftmost factor
        type(butterfly_UV) :: ButterflyV !< rightmost factor
        type(butterflymatrix), allocatable :: ButterflyMiddle(:, :) !< middle factor
        type(butterfly_kerl), allocatable :: ButterflyKerl(:) !< interior factors
        type(butterfly_skel), allocatable :: ButterflySkel(:) !< keep track of skeleton columns or rows of each level

        ! the following is for blocks in H matrix solver
        type(matrixblock), pointer :: father => null() !< pointer to its fater
        type(matrixblock), pointer :: sons(:, :) => null() !< pointer to its children
        type(list), allocatable::lstblks(:) !< lstblks(level) is the list of blocks at that level
        ! integer prestyle   !< the block style before the split operation 1: full block 2: compressed block 4: hierarchical block
        ! integer data_type  !< the block data_type, need better documentation later
        ! integer nested_num !< depreciated
        integer, allocatable :: ipiv(:)        !< permutation of the LU of the dense diagonal blocks
        integer blockinfo_MPI(MPI_Header) !< high-level data extracted from the index message: 1. level 2. row_group 3. col_group 4. nested_num(depreciated) 5. style 6. prestyle(depreciated) 7. data_type(depreciated) 8. level_butterfly 9. length_Butterfly_index_MPI 10. length_Butterfly_data_MPI 11. memory (depreciated)
        integer length_Butterfly_index_MPI !< length of the index message, the first INDEX_Header integers are 1. decpreciated 2. rankmax 3. level_butterfly. 4. num_blocks
        integer length_Butterfly_data_MPI !< length of the value message
        DT, allocatable :: fullmat_MPI(:) !< massage for the dense blocks
        integer, allocatable :: Butterfly_index_MPI(:) !< index message the first 4 entries are: 1. depreciated 2. depreciated 3. level_butterfly 4. num_blocks
        DT, allocatable :: Butterfly_data_MPI(:) !< value message
        type(list):: lstr, lstc !< a list of intersections
        type(intersect), allocatable::inters(:) !< an array of intersections
        DT, allocatable:: R(:,:), Rc(:,:), MVP(:,:),MVPc(:,:) !< temporary results for non-transposed and conjugate transposed MVP results and input
    end type matrixblock


    type fft_circulant_MD
        integer:: ready = 0
        integer:: Ndim = 0
        integer, allocatable:: dims_in(:)
        integer, allocatable:: dims_out(:)
        integer, allocatable:: dims_pad(:)
        integer:: npad = 0
        integer:: nfreq = 0
        integer:: plan_mode = 2
        integer, allocatable:: input_pad_idx(:)
        integer, allocatable:: output_pad_idx(:)
        type(c_ptr):: plan_f = c_null_ptr
        type(c_ptr):: plan_b = c_null_ptr
        DTC, allocatable:: kernel_hat(:)
    end type fft_circulant_MD

    !>**** butterfly or LR structure in tensor format
    type matrixblock_MD
        integer Ndim !< dimensionality
        integer pgno !< process group
        integer pgno_db !< process group when MPI count is doubled
        integer level !< level in BPACK
        integer, allocatable:: col_group(:) !< column group number per dimension
        integer, allocatable:: row_group(:) !< row group number per dimension
        integer style !< 1: full block 2: compressed block 4: hierarchical block
        integer level_butterfly !< butterfly levels
        integer:: level_half = 0 !< the butterfly level where the row-wise and column-wise orderings meet
        integer:: rankmax=0 !< maximum butterfly ranks
        integer:: rankmin=BPACK_BigINT !< minimum butterfly ranks
        integer dimension_rank !< estimated maximum rank
        integer, allocatable:: M(:), N(:) !< size of the block
        integer, allocatable:: M_loc(:), N_loc(:) !< local size of the block
        integer, allocatable:: headm(:), headn(:) !< header indices in row and column dimension
        integer, pointer:: M_p(:, :, :) => null() !< row sizes of all processes sharing this block
        integer, pointer:: N_p(:, :, :) => null() !< column sizes of all processes sharing this block
        integer, pointer:: ms(:,:) => null() !< sizes of accummulated local leaf row blocks
        integer, pointer:: ns(:,:) => null() !< sizes of accummulated local leaf column blocks
        DT, pointer :: fullmat(:, :) => null() !< full matrix entries
        type(zfpquant):: FullmatZFP !< ZFP quantity for compressing fullmat
        type(TTtype):: FullmatQTT !< QTT quantity for compressing fullmat
        type(fft_circulant_MD), pointer :: FullmatFFT => null() !< FFT circulant data for translational-invariant dense tensor blocks
        type(zfpquant), allocatable :: MiddleZFP(:) ! ZFP quantity array for compressing ButterflyMiddle
        type(TTtype), allocatable :: MiddleQTT(:) ! QTT quantity array for compressing ButterflyMiddle
        integer, allocatable::nr_m(:),nc_m(:) !< local number of middle-level row and column groups per dimension. The global number will be nr_m(dim_i)=2^level_half and nc_m(dim_i)=2^(level_butterfly-level_half)
        integer, allocatable:: idx_r_m(:), idx_c_m(:) !< starting index for the middle-level groups per dimension
        type(butterfly_UV_MD), allocatable :: ButterflyU(:) !< leftmost factor of length product(nr_m)
        type(butterfly_UV_MD), allocatable :: ButterflyV(:) !< rightmost factor of length product(nc_m)
        type(butterflymatrix), allocatable :: ButterflyMiddle(:) !< middle factor of sizes product(nr_m) * 2^(level_butterfly-level_half)
        type(butterfly_kerl_MD), allocatable :: ButterflyKerl_L(:,:) !< left half interior factors of sizes product(nr_m) * (level_butterfly-level_half)
        type(butterfly_kerl_MD), allocatable :: ButterflyKerl_R(:,:) !< right half interior factors of sizes product(nr_c) * level_half
        type(butterfly_skel_MD), allocatable :: ButterflySkel_L(:,:) !< keep track of skeleton rows of each level (left half), sizes product(nr_m) * (level_butterfly-level_half+1)
        type(butterfly_skel_MD), allocatable :: ButterflySkel_R(:,:) !< keep track of skeleton columns of each level (right half), sizes product(nr_c) * (level_half+1)

        ! the following is for blocks in H matrix solver
        type(matrixblock_MD), pointer :: father => null() !< pointer to its fater
        type(matrixblock_MD), pointer :: sons(:, :) => null() !< pointer to its children
        ! integer prestyle   !< the block style before the split operation 1: full block 2: compressed block 4: hierarchical block
        ! integer data_type  !< the block data_type, need better documentation later
        ! integer nested_num !< depreciated
        integer, allocatable :: ipiv(:)        !< permutation of the LU of the dense diagonal blocks
        integer blockinfo_MPI(MPI_Header) !< high-level data extracted from the index message: 1. level 2. row_group 3. col_group 4. nested_num(depreciated) 5. style 6. prestyle(depreciated) 7. data_type(depreciated) 8. level_butterfly 9. length_Butterfly_index_MPI 10. length_Butterfly_data_MPI 11. memory (depreciated)
        integer length_Butterfly_index_MPI !< length of the index message, the first INDEX_Header integers are 1. decpreciated 2. rankmax 3. level_butterfly. 4. num_blocks
        integer length_Butterfly_data_MPI !< length of the value message
        DT, allocatable :: fullmat_MPI(:) !< massage for the dense blocks
        integer, allocatable :: Butterfly_index_MPI(:) !< index message the first 4 entries are: 1. depreciated 2. depreciated 3. level_butterfly 4. num_blocks
        DT, allocatable :: Butterfly_data_MPI(:) !< value message
        type(list):: lstr, lstc !< a list of intersections
        type(intersect), allocatable::inters(:) !< an array of intersections
        integer:: trans_invariant_dup = 0 !< 1: this HTENSOR block reuses the tensor data of trans_rep
        integer:: trans_rep_idx = 0 !< local block index of trans_rep on this MPI rank
        type(matrixblock_MD), pointer :: trans_rep => null() !< representative block for translational-invariant tensor kernels
    end type matrixblock_MD




    !>**** one layer in a Bplus
    type onelplus
        integer Nbound !< # of corrected blocks that are further decomposed into deeper layers
        integer:: Nbound_loc = -1 !< -1: matrices_block holds all Nbound blocks; >=0: matrices_block only holds the Nbound_loc blocks owned by this process (see BP_nblk)
        integer:: groupm_start = -1 !< (only set when Nbound_loc>=0) the first row group at the level of this layer, i.e., the group of the first row of boundary_map
        integer, allocatable::blk_loc(:,:) !< (only allocated when Nbound_loc>=0) same shape as boundary_map: index in matrices_block of each inadmissible pair, or -1 if not owned by this process
        integer rankmax !< maximum butterfly rank on this layer
        type(matrixblock), pointer:: matrices_block(:) => null()
        integer, allocatable::boundary_map(:,:) !< inadmisible subgroups for each subgroup
    end type onelplus


    !>**** one layer in a Bplus
    type onelplus_MD
        integer(kind=8) Nbound !< # of corrected blocks that are further decomposed into deeper layers
        integer Nbound_loc !< # local # of corrected blocks that are further decomposed into deeper layers
        integer Nboundall
        integer level_butterfly !< # butterlfy level for all blocks on this level
        integer rankmax !< maximum butterfly rank on this layer
        type(matrixblock_MD), pointer:: matrices_block(:) => null()
        integer, allocatable::boundary_map(:,:,:) !< inadmisible subgroups for each subgroup
        integer:: trans_ndup = 0 !< # compact single-rank occurrences that reuse representative blocks
        integer, allocatable:: trans_dup_row_group(:,:), trans_dup_col_group(:,:)
        integer, allocatable:: trans_dup_rep(:)
        integer, allocatable:: trans_dup_member_offset(:), trans_dup_member_list(:)
    end type onelplus_MD


    !>**** Bplus structure
    type blockplus
        integer level !< block level in BPACK
        integer col_group !< column group number
        integer row_group !< row group number
        integer pgno   !< process group number
        integer Lplus  !< Number of Bplus layers
        integer ind_ll, ind_bk !< iterator of level and block number in a blockplus
        real(kind=8):: boundary(2) = 0 !< A analytical seperator defined by one out of three coordinates, boundary(1): direction, boundary(2): value
        type(onelplus), pointer:: LL(:) => null() !
        integer:: leaf_level = -1 !< (only set when the blocks are kept locally) tree level of leaf_head
        integer, allocatable:: leaf_head(:) !< (only allocated when the blocks are kept locally) head index of every group at level leaf_level, followed by Nunk+1
    end type blockplus


    !>**** Bplus structure
    type blockplus_MD
        integer level !< block level in BPACK
        integer, allocatable:: col_group(:) !< column group number
        integer, allocatable:: row_group(:) !< row group number
        integer pgno   !< process group number
        integer Lplus  !< Number of Bplus layers
        integer ind_ll, ind_bk !< iterator of level and block number in a blockplus
        type(onelplus_MD), pointer:: LL(:) => null() !
        type(vec_redist_plan_MD), allocatable:: vec_redist_plans(:) !< cached MD vector redistribution plans
        type(vec_mvp_cache_MD), allocatable:: vec_mvp_cache(:) !< cached trans-invariant MD MVP local vectors
    end type blockplus_MD


    !>**** Structure holding block-diagonal approximations as the Schultz initial guess
    type bdiag
        integer splitlevel  !< level number
        integer N_block !< # of diagonal blocks
        integer Bidxs, Bidxe   !< indice range of my local groups
        type(matrixblock), pointer:: BF_inverse(:) => null() !< inverse blocks
    end type bdiag

    !>**** Structure holding operand in Schulz iteration
    type schulz_operand
        type(bdiag)::bdiags !< block diagonal preconditioner as the initial guess
        type(matrixblock):: matrices_block !< the original butterfly B in I+B
        real(kind=8)::A2norm !< largest singular value of B in I+B
        real(kind=8)::scale !< scalar carried on Identities
        real(kind=8), allocatable::diags(:)
        integer order !< order of schulz iteration
        integer hardstart !< 1: use X0=alphaA^* as the initial guess 0: use block-diagonal approximation of A with recursive inversion as the intial guess
    end type schulz_operand

    !>**** Symmetric HODLR factor associated with one binary-tree node.
    ! The tall bases remain in the HODLR block-row layout.  The dense correction
    ! factor and its pivots are stored only on the node process-group head.
    type hodlr_symfactor
        integer :: pgno = 0
        integer :: pgno0 = 0, pgno1 = 0
        integer :: rank = 0
        integer :: head0 = 0, head1 = 0
        integer :: nloc0 = 0, nloc1 = 0
        integer :: info = 0
        DTR :: jitter = 0
        integer, allocatable :: ipiv(:)
        DT, allocatable :: Q0(:, :), Q1(:, :)
        DT, allocatable :: Z0(:, :), Z1(:, :)
        DT, allocatable :: G0(:, :), G1(:, :)
        DT, allocatable :: S(:, :)
    end type hodlr_symfactor

    !>**** One level in BPACK
    type cascadingfactors
        integer level  !< level number
        integer N_block_forward !< # of forward blocks
        integer N_block_inverse !< # of inverse blocks
        integer Bidxs, Bidxe   !< indice range of my local groups
        type(blockplus), pointer:: BP(:) => null()  !< forward blocks
        type(blockplus), pointer:: BP_inverse(:) => null() !< inverse blocks
        type(blockplus), pointer:: BP_inverse_update(:) => null() !< updated blocks dimension-wise matching forward blocks
        type(blockplus), pointer:: BP_inverse_schur(:) => null() !< schur complement blocks
        type(hodlr_symfactor), allocatable :: SymFactor(:) !< symmetric factors for inverse blocks
    end type cascadingfactors

    !>**** HODLR/HODBF structure
    type hobf
        integer Maxlevel, N !< HODLR/HODBF levels and sizes
        integer ind_lv, ind_bk !< iterator of level and block number in a HODLR/HODBF
        DTR:: logabsdet=0 !< store the value of logdet
        DT:: phase=1 !< store the sign of logdet
        type(cascadingfactors), allocatable::levels(:) !
        DT,allocatable::fullmat2D(:,:) !< store the full matrix in 2D block-cyclic fashions
        type(c_ptr) :: gpu = c_null_ptr !< GPU state of the owning Bmatrix (HODLR_use_gpu > 0), borrowed from Bmatrix%gpu
        logical :: gpu_host_stale = .false. !< the host copies of the low-rank factors built on the GPU are unfilled (HODLR_gpu_fetch_host)
    end type hobf


    !>**** Hmatrix structure
    type Hmat
        integer Maxlevel, N !< H matrix levels and sizes
        integer Dist_level !< used in Hmatrix solver, the level at which parallelization is performed
        integer idxs, idxe !< same as msh%idxs and msh%idxe
        DTR:: logabsdet=0 !< store the value of logdet
        DT:: phase=1 !< store the sign of logdet
        integer, pointer:: N_p(:, :) => null() !< row sizes of all processes sharing this Hmat
        type(basisgroup), allocatable:: basis_group(:) !< basis_group at the Dist_level level, this is needed as msh is not currently passed to matvec interface
        integer:: myArows=0,myAcols=0 !< local number of row and column blocks
        type(matrixblock), pointer :: Local_blocks(:, :) => null()
        type(matrixblock), pointer :: Local_blocks_copy(:, :) => null() !< copy of the forward matrix
        type(matrixblock), pointer :: Computing_matricesblock_m(:, :) => null(), Computing_matricesblock_l(:, :) => null(), Computing_matricesblock_u(:, :) => null()
        type(block_ptr), pointer:: blocks_1(:)=> null(), blocks_2(:)=> null()
        type(list), allocatable::lstblks(:) !< lstblks(level) is the list of blocks at that level
        type(list),allocatable::admissibles(:) !< a list of admissible and inadmissible groups per each group
        type(iarray),allocatable::colorsets(:) !< the colorset (an integer array) of each level
        DT,allocatable::fullmat(:,:) !< store the full matrix for debugging purpose
        DT,allocatable::fullmat2D(:,:) !< store the full matrix in 2D block-cyclic fashions
    end type Hmat

    !>**** HSS structure
    type hssbf
        integer Maxlevel, N !< HSS levels and sizes
        ! ! integer ind_lv,ind_bk ! iterator of level and block number in a hssbf/shnbf
        type(blockplus)::BP, BP_inverse !< a single butterfly plus for the entire matrix
        DT,allocatable::fullmat2D(:,:) !< store the full matrix in 2D block-cyclic fashions
    end type hssbf

    !>**** HSS_MD structure
    type hssbf_md
        integer Maxlevel, Ndim !< HSS_MD levels and dimensionility
        integer, allocatable:: N(:) !< size per dimension
        ! ! integer ind_lv,ind_bk ! iterator of level and block number in a hssbf_md/shnbf_md
        type(blockplus_MD)::BP !< a single butterfly plus for the entire matrix
    end type hssbf_md

    !>**** HTENSOR structure
    type Hmat_md
        integer Maxlevel, Ndim !< HTENSOR levels and dimensionility
        integer, allocatable:: N(:) !< size per dimension
        type(blockplus_MD)::BP !< a single butterfly plus for the entire matrix
    end type Hmat_md


    type SVD_quant
        DT, allocatable:: matU(:,:),matV(:,:)
        DTR,allocatable:: Singular(:)
    end type SVD_quant

    type Bmatrix
        integer Maxlevel
        type(c_ptr) :: h2 = c_null_ptr
        type(c_ptr) :: gpu = c_null_ptr !< GPU state (the GPU evaluator of the entries, HODLR device data), owned here
        type(c_ptr) :: dist64 = c_null_ptr !< a format 1, 2, 3 or 5 matrix made with c_bpack_construct_init_distributed64: its layout, points and 64-bit callbacks (C_BPACK_wrapper.cpp), owned here
        DT, allocatable::xtrue(:,:), b_true(:,:) !< sparse verification vector and exact product retained for solve-error checks
        type(hobf), pointer::ho_bf => null()
        type(Hmat), pointer::h_mat => null()
        type(hssbf), pointer::hss_bf => null()
        type(hssbf_md), pointer::hss_bf_md => null()
        type(Hmat_md), pointer::h_mat_md => null()
    end type Bmatrix

    !>**** intermidate vectors for applying a butterfly
    type RandomBlock
        integer level_butterfly
        type(butterfly_kerl), allocatable :: RandomVectorRR(:)
        type(butterfly_kerl), allocatable :: RandomVectorLL(:)
    end type RandomBlock

    !>**** intermidate vectors for applying a butterfly
    type butterfly_vec
        type(butterfly_kerl), allocatable :: vec(:)
    end type butterfly_vec

    !>**** BPACK solver options
    type Hoption

        integer::format !< HODLR, HMAT, HSS, HSS_MD, BLR
        integer::verbosity !< printlevel -1: no printing except error and warning. 0: default printing. 1: print info for each high-level operation 2: print information for each low-level operation

        ! options for Bplus, Butterfly or LR
        integer::LRlevel  !< The top LRlevel level blocks are butterfly or Bplus
        integer::sym !< 1: symmetric real HODLR compression/factorization (format=HODLR, LRlevel=0)
        integer:: lnoBP !< the bottom lnoBP levels are either Butterfly or LR, but not Bplus
        integer:: bp_cnt_lr !< only print the rank in the top-layer butterfly of a Bplus
        integer:: TwoLayerOnly  !< restrict Bplus as Butterfly + LR
        real(kind=8) touch_para   !< parameters used to determine whether one patch is closer to seperator
        real(kind=8) sample_para   !< parameters used for linear-complexity ID-butterfly, # of row/columns samples is sample_para*2*butterfly_rank
        real(kind=8) sample_para_outer   !< parameters used for linear-complexity ID-butterfly, # of row/columns samples is sample_para*2*butterfly_rank
        ! integer sample_heuristic   !< 1: use skeleton rows/columns from the previous block during BF compression assuming they should share similar skeletons
        integer:: pat_comp !< pattern of entry-evaluation-based butterfly compression: 1 from right to left, 2 from left to right, 3 from outer to inner
        integer:: use_zfp  !< 1: use zfp for the dense blocks (zfp must be used to install ButterflyPACK) 2: use zfp for the dense blocks (excluding diagonal blocks) 0: do not use zfp
        integer:: use_parsec  !< 1: use PaRSEC PTG factorization when ButterflyPACK is built with PaRSEC support 0: use the native factorization
        integer:: use_qtt  !< 1: use qtt for the dense blocks 0: do not use qtt

        ! options for matrix construction
        integer Hextralevel !< HMAT: extra levels for top partitioning of the H matrix based on MPI counts. BLR: Maxlevel-hextralevel is the level for defining B-LR/B-BF blocks
        integer forwardN15flag !< 1 use N^1.5 algorithm. 0: use NlogN pseudo skeleton algorithm. 2: use NlogN first, if not accurate enough, switch to N^1.5. 3: use tree-based adaptive sampling for NlogN pseudo skeleton algorithm.
        real(kind=8) tol_comp      !< matrix construction tolerance
        integer::Nmin_leaf !< leaf sizes of BPACK tree
        integer nogeo !< 1: no geometrical information available to BPACK, use NATUTAL or TM_GRAM clustering        0: geometrical points are available for TM or CKD clustering 2: no geometrical information available, but a user-defined distance function and compressibility function is provided. 3: no geometrical information available, but an array of knn*N indicating the knn neighbours of each element is provided. 4: geometrical information available for TM or CKD clustering, and an array of knn*N indicating the knn neighbours of each element is provided
        integer per_geo !< 1: the geomerical points are periodical. 0: the points are not periodical
        real(kind=8):: periods(Ndim_max) !< the periods in each dimension (currently only supports maximum of 3 dimensions) of the geometry points when per_geo=1
        integer xyzsort !< clustering methods given geometrical points: CKD: cartesian kd tree SKD: spherical kd tree (only for 3D points) TM: (2 mins no recursive)
        integer::RecLR_leaf !< bottom level operations in a recursive merge-based LR compression: SVD, RRQR, ACA, BACA
        real(kind=8):: near_para !< parameters used to determine whether two groups are nearfield or farfield pair
        real(kind=8):: knn_near_para !< parameters used to determine whether two groups are nearfield or farfield pair, used for knn search
                                     !< (a point's candidates: the points of the leaf groups whose ancestors are all near its leaf's,
                                     !< |c_P - c_Q| <= knn_near_para*(r_P + r_Q)/2).  With every leaf holding more than knn points,
                                     !< knn_near_para = 6 is the most any points need: the lists are then exact (a point's k-th
                                     !< neighbour lies within 2 r of its leaf's centre; 10 if a group's radius may exceed its
                                     !< parent's).  The default 3 is exact on smoothly distributed points (about 2.4 needed for
                                     !< leaves of 200 points in 3D) at far fewer candidates, but can miss the neighbours of a point
                                     !< grouped across a gap with a distant cluster (up to 6 needed); below about 2.5 even smooth points lose neighbours.
        real(kind=8):: scale_factor !< parameters used to scale matrix entries
        integer::rmax !< maximum rank truncation
        integer:: elem_extract !< 1: use user-defined element extraction 0: use user-defined formula
        integer:: cpp !< 1: use user-defined c/cpp functions 0: use user-defined fortran functions
        integer:: knn !< number of nearest neighbour points for each point
        integer:: fastsample_tensor !< 0: uniformly sample each dimension. 1: uniformly sample the rows of the unfolded matrices on top of 0. 2: use translation invariance
        integer:: trans_invariant !< 1: reuse HTENSOR blocks by relative offset; 2: reuse by squared offset distance
        integer:: htensor_mvp_level_batch !< number of HTENSOR levels grouped in one MVP call; 1 keeps level-by-level memory
        integer:: reduction_threshold !< 7: H2 process-reduction threshold
        integer:: H2_unstructured !< 1: use the color-only unstructured H2 backend; 0: structured Color/CA
        integer:: CA_level !< first H2 level using communication-avoiding factorization; 10000 selects color
        integer:: H2_use_sketch !< H2 ID mode: 0 full workspace, 1 materialized sketch, 2 streamed sketch when H2_ID_proxy!=2
        integer:: H2_lazy_schur !< H2 color Schur mode: 0 eager, 1 lazy far, 2 lazy far plus generated near
        integer:: H2_compress_factors !< H2 GPU lossy compression (nvCOMP bitcomp) at tol_comp: 0 off, 1 on: the factors kept on the device for the solve (X_NR, T, X_SR) and the factorization's own data (the fill sources later waves and the level transition read, the near and parent blocks held under memory pressure, the CA blocks on more than one rank), so the factorization is lossy too, within the tolerance; with H2_partial instead the F22 records the Schur complement's entries and products read, kept on the host at 0.02 tol_comp (the partial solves' factors uncompressed); for a compression-only H2 (precon 2, GPU compression, symmetric kernel) its coupling and leaf near blocks: not stored with a GPU entry evaluator (the device matvec evaluates each block where it reads it; the host matvec and entry extraction then cannot read them), otherwise kept compressed at 0.02 tol_comp on the device and the host; no other value
        integer:: H2_GEMM_split !< maximum OpenMP task split for one H2 color work item; 0 disables splitting
        integer:: H2_XRR_factor !< H2 X_RR pivot factorization: 0 Bunch-Kaufman, 1 LU with partial pivoting
        integer:: H2_use_gpu !< H2 Color levels: 0 CPU, 1 GPU backend, its real double GEMMs on the FP64 tensor cores (2, the old tensor-core mode, is taken as 1; requires a build with enable_h2_gpu)
        integer:: HODLR_use_gpu !< HODLR (format 1, LRlevel 0): 0 CPU, 1 GPU backend, 2 GPU backend with FP64 tensor-core GEMMs (requires a build with enable_h2_gpu)
        integer:: HODLR_gpu_pieces !< HODLR GPU construction (HODLR_use_gpu > 0): pieces per rank of a low-rank block shared by several ranks, spread over its ranks by estimated cost (rounded down to a power of 2; 1: the CPU's pieces, each on its rank)
        integer:: H2_CA_staged_halo !< H2 CA halo mode: 0 legacy gather, 2 staged/overlapped gather
        integer:: H2_CA_owner_component !< H2 CA component ownership: 0 replicated, 3 asynchronous owner schedule
        integer:: H2_CA_solve !< H2 GPU, replicated CA levels (H2_CA_owner_component 0): how the level is solved: 0 replicated (the ghosts' factors kept, applied again on every rank holding them), 1 home (each box's factors applied by its home rank only, the ghosts' factors not kept; the vector exchanged by wave)
        integer:: H2_CA_pack_shared !< H2 GPU, replicated CA levels (H2_CA_owner_component 0, H2_compress_factors 1): the near blocks held by more than one rank packed through the ghosts' groups: 0 auto (when the level's estimate does not fit under the hold limit), 1 always, 2 never (no rank packs them; the card must hold them raw)
        integer:: H2_CA_owner_serial !< 1: serialize the CA component-owner schedule as a correctness oracle
        integer:: H2_ID_radius !< diagnostic H2 ID neighborhood radius; 2 keeps the standard workspace
        integer:: H2_ID_proxy !< H2 ID proxy mode: 0 none, 1 geometric surface, 2 adaptive row sampling
        integer:: H2_ID_proxy_points !< geometric surface samples for H2 ID proxy mode 1
        integer:: H2_partial !< H2 partial factorization (H2_unstructured 1, sym 0): the first H2_partial points in input order (F11) are eliminated, the rest (F22) retained; the object then serves the front's partial solves and the Schur complement F22 - F21 F11^-1 F12 (c_bpack_partial_*); 0 (default): full factorization
        integer:: H2_partial_extract !< H2 partial factorization (H2_partial > 0, H2_use_gpu 1): where the Schur complement's entries (c_bpack_extractelement) are computed: 0 auto (default: the device when the records are on it and the call is large enough, else the host), 1 the device when the records are on it, 2 the host
        integer:: H2_extract !< compression-only H2 (precon 2, H2_use_gpu 1): where a compressed H2's entries (c_bpack_extractelement) are computed: 0 auto (default: the host - the device path is measurably slower in situ, see the measurement in GPU_BACKEND/h2_gpu/extract_device.hpp), 1 the device when the compression kept its blocks there, 2 the host
        real(kind=8):: H2_s_op !< H2 IDs: absolute floor tol_comp*H2_s_op on the rank rule, |R_kk| > max(tol_comp |R_11|, tol_comp H2_s_op); 0 off (default). At most ||A|| for compression-only H2 (precon 2), at most 1/||A^-1|| for the factorization (K + tau^2 I: tau^2)
        integer:: use_fft_circulant !< 1: use reduced-kernel FFT circulant MVP, 2: build FFT circulant from fullmat then free fullmat
        integer:: fftw_plan_mode !< FFTW apply-plan mode: 0 estimate, 1 measure, 2 patient, 3 exhaustive

        ! options for inversion
        real(kind=8) tol_LS       !< tolerance in pseudo inverse
        real(kind=8) tol_Rdetect  !< tolerance to detect numerical ranks
        real(kind=8) tol_rand     !< tolerance for randomized contruction, mostly used in matrix inversion
        real(kind=8) jitter     !< jittering for dense diagonal blocks
        integer iter_solver     !< the choice of iterative solvers (GMRES, TFQMR, IterativeRefinement or CG)
        integer gmres_restart   !< the restart length of GMRES (iter_solver 2)
        integer powiter     !< order of power iteration in randomized LR
        integer less_adapt     !< 0 for rank adaptation for all BF levels, 1 for rank adaptation for the outtermost BF levels
        integer::schulzorder !< order (>=2) of schultz iteration
        integer::schulzhardstart !< 1: use X0=alphaA^* as the initial guess 0: use block-diagonal approximation of A with recursive inversion as the intial guess
        integer::schulzsplitlevel !< number of levels to split A for block-diagonal approximation
        integer::schulzlevel !< (I+B)^-1 is computed by schultz iteration for butterfly with more than schulzlevel levels
        integer::rank0 !< intial guess of ranks
        real(kind=8)::rankrate !< increasing rate of rank estimates per iteration
        integer::itermax !< max number of iteration in randomized schemes
        integer::ILU !< only perform LU on dense diagonal blocks, used only in the context of H-LU
        integer::Nbundle !< multiply Nbundle sets of vectors together in randomized schemes

        ! options for solve
        real(kind=8) tol_itersol  !< tolerance for iterative solvers
        integer n_iter  !< maximum number of iterations for iterative solver
        integer precon  !< DIRECT: use factored BPACK as direct solver, BPACKPRECON: use factored BPACK as preconditioner, NOPRECON: use forward BPACK as fast matvec,
        integer IR_HODLR !< maximum HODLR direct-solve refinement steps; 0 disables refinement

        ! options for error checking
        integer::level_check !< check compression quality by picking random entries at level_check (only work for nmpi=1 now)
        integer::ErrFillFull !< check compression quality by computing all block elements
        integer::ErrSol !< check solution quality by using artificially generated true solution vector
        integer::BACA_Batch !< batch size in batch ACA; rows per in H2 skeletonization when proxy mode h2_id_proxy=2; rows per interval in butterfly when forwardN15flag=3
        integer::LR_BLK_NUM !< sqrt of number of bottom-level subblocks in blocked LR

    end type Hoption

    !>**** statistics
    type Hstat
        real(kind=8) Time_random(5)  !< Intialization, MVP, Reconstruction, Reconstruction of one subblock
        real(kind=8) Time_Sblock, Time_Inv, Time_SMW, Time_PartialUpdate, Time_Fill, Time_RedistB, Time_RedistV, Time_Sol, Time_BLK_MVP, Time_C_Mult, Time_C_Mult_Wrapper, Time_C_Mult_Block, Time_C_Mult_FullBlock, Time_C_Extract, Time_Entry, Time_Entry_Traverse, Time_Entry_BF, Time_Entry_Comm
        real(kind=8) Time_C_Mult_Init, Time_C_Mult_Right, Time_C_Mult_All2All, Time_C_Mult_Middle, Time_C_Mult_Left, Time_C_Mult_Cleanup
        real(kind=8) Time_C_Mult_RedistIn, Time_C_Mult_RedistOut, Time_C_Mult_Level, Time_C_Mult_TransPlan
        real(kind=8) Time_C_Mult_RedistSelf, Time_C_Mult_RedistPack, Time_C_Mult_RedistMPI, Time_C_Mult_RedistUnpack
        real(kind=8) Time_C_Mult_RedistSetup, Time_C_Mult_RedistSetupLocal, Time_C_Mult_RedistAlloc, Time_C_Mult_RedistFree, Time_C_Mult_RedistTotal
        real(kind=8) Time_C_Mult_Pack, Time_C_Mult_Full, Time_C_Mult_Unpack, Time_C_Mult_Final
        real(kind=8) Time_C_Mult_Reshape, Time_C_Mult_Gemm
        real(kind=8) :: Cnt_C_Mult_Gemm_Group = 0d0, Cnt_C_Mult_Gemm_Task = 0d0, Flop_C_Mult_Gemm = 0d0, Time_C_Mult_Gemm_Task = 0d0   !< MD matvec block GEMMs: passes, tasks, flops, in-task time (MDSPLIT diagnostics)
        real(kind=8) Time_C_Mult_Reshape_Init, Time_C_Mult_Reshape_Right, Time_C_Mult_Reshape_Middle, Time_C_Mult_Reshape_Left, Time_C_Mult_Reshape_Final
        real(kind=8) Time_C_Mult_FFT_Total, Time_C_Mult_FFT_Check, Time_C_Mult_FFT_Apply, Time_C_Mult_FFT_Alloc
        real(kind=8) Time_C_Mult_FFT_Input, Time_C_Mult_FFT_Forward, Time_C_Mult_FFT_Multiply, Time_C_Mult_FFT_Backward, Time_C_Mult_FFT_Output
        real(kind=8) Time_BF_MVP_Gemm, Time_BF_MVP_Gemm_Leaf, Time_BF_MVP_Gemm_Kernel, Time_BF_MVP_Exchange, Time_BF_MVP_All2All, Time_BF_MVP_Other
        real(kind=8) Time_Direct_LU, Time_Add_Multiply, Time_Multiply, Time_XLUM, Time_Split, Time_Comm, Time_Idle, Time_Factor
        real(kind=8) Mem_Current, Mem_peak, Mem_Sblock, Mem_SMW, Mem_Direct_inv, Mem_Direct_for, Mem_int_vec, Mem_Comp_for, Mem_Fill, Mem_Factor
        real(kind=8) Flop_Fill, Flop_Factor, Flop_Sol, Flop_C_Mult, Flop_C_Extract, Flop_BF_MVP_Gemm_Leaf, Flop_BF_MVP_Gemm_Kernel, Flop_Tmp
        !< the butterfly extraction's gemms (BF_block_extraction): how many
        !< and the seconds inside them, to separate the arithmetic from the
        !< per-block work around it.  Reset with Flop_Tmp.
        real(kind=8) :: Cnt_Extract_Gemm = 0d0, Time_Extract_Gemm = 0d0
        !< the GPU backend's first-use costs a construction paid (a GPU evaluator's
        !< warm-up: an NVRTC compile, a first launch), left out of Time_Fill
        real(kind=8) :: Time_GPU_Warmup = 0d0
        integer, allocatable:: rankmax_of_level(:), rankmin_of_level(:) !< maximum and minimum ranks observed at each level of BPACK during matrix fill
        integer, allocatable:: rankmax_of_level_global(:) !< maximum ranks among all processes observed at each level of BPACK during matrix fill
        integer, allocatable:: rankmax_of_level_global_factor(:) !< maximum ranks among all processes observed at each level of BPACK during matrix factorization
        integer, allocatable:: Add_random_CNT(:), Mul_random_CNT(:), XLUM_random_CNT(:) !< record number of randomized operations
        real(kind=8), allocatable:: Add_random_Time(:), Mul_random_Time(:), XLUM_random_Time(:) !< record number of randomized operations
        integer, allocatable:: leafs_of_level(:) !< number of compressed blocks at each level
    end type Hstat

    !>**** quantities related to geometries, meshes, unknowns and points
    type mesh
        integer Nunk !< size of the matrix
        logical :: distributed64 = .false. !< uses the distributed 64-bit ordering interface: no xyz, new2old
                                           !< or old2new; the entry callbacks take tree indices (1-based)
        integer(c_int64_t) :: Nunk64 = 0
        integer(c_int64_t) :: Ninput_loc64 = 0
        integer(c_int64_t) :: Ninternal_loc64 = 0
        integer(c_int64_t) :: idxs64 = 1
        integer(c_int64_t) :: idxe64 = 0
        integer Dist_level !< used in Hmatrix solver, the level at which parallelization is performed
        integer Maxgroup !< number of nodes in the partition tree
        integer idxs, idxe  !< range of local row/column indices after reordering
        real(kind=8), allocatable:: xyz(:, :)   !< coordinates of the points
        integer, allocatable:: new2old(:) !< index mapping from new ordering to old ordering
        integer, allocatable:: old2new(:) !< index mapping from old ordering to new ordering
        integer, allocatable::pretree(:) !< dimension 2**Maxlevel containing box size of each leaf node
        integer, allocatable::nns(:, :) !< index (after permutation) of k-nearest neighbours for each point
        !< (not allocated for a distributed64 matrix: each rank holds its own range's lists in the
        !< state below, read with BPACK_knn_fetch, or BPACK_knn_stage and BPACK_knn_lookup)
        type(c_ptr) :: dist64 = c_null_ptr !< (distributed64) the matrix's state (C_BPACK_wrapper.cpp; owned by
                                           !< Bmatrix%dist64): its points' window, and with knn > 0 its lists'
        integer, allocatable:: knn_edges(:) !< (distributed64) the points whose lists are staged (sorted, distinct)
        integer, allocatable:: knn_rows(:, :) !< (distributed64) their lists, size(knn_edges) x knn
        type(basisgroup), allocatable:: basis_group(:)
    end type mesh

    !>**** quantities related to specific matrix kernels
    !>**** a low-rank term U V^T added to every entry of a matrix's construction (c_bpack_set_entry_addend), its rows
    !> distributed as the matrix's: this rank's rows of U and V, then rows fetched from the ranks owning them
    !> (BPACK_addend_fetch) while needed
    type entry_addend
        DT, allocatable :: u(:, :), v(:, :) !< the rows held: this rank's first (slots 1 .. nu_loc, nv_loc), then fetched ones
        integer, allocatable :: umap(:), vmap(:) !< the slot of each row (tree order) of U, V; 0: not held
        integer, allocatable :: urow(:), vrow(:) !< the row of each slot
        integer, allocatable :: mp(:, :), np(:, :) !< the rows of U, V each rank of the term's group owns (first, last)
        integer :: nu = 0, nv = 0 !< the slots in use
        integer :: nu_loc = 0, nv_loc = 0 !< of them this rank's own rows
        integer :: r = 0 !< the rank of the term
        integer :: head = 0 !< MyID of the first rank of the term's group (the matrix's ranks)
        logical :: on_device = .false. !< the GPU construction holds the rows and adds the term to the entries it takes from the host (HODLR_gpu_addend_begin)
        logical :: skip = .false. !< element_Zmn_blocklist_user leaves the term out (while HODLR_gpu_host_entries lets the device add it)
    end type entry_addend

    type kernelquant

        DT, allocatable :: matZ_glo(:, :) !< Full Matrix: the full matrix to sample its entries
        type(entry_addend), allocatable :: addend !< a low-rank term added to every entry the matrix's construction takes (c_bpack_set_entry_addend)
        type(c_ptr) :: gpu_entries = c_null_ptr !< a butterfly's GPU evaluator (c_bf_set_gpu_*), bound by its construction: element_Zmn_blocklist_user takes the entries from the device

        class(*), pointer :: QuantApp => null() !< Kernels Defined in Fortran: pointer to the user-supplied derived type for computing one element of Z
        procedure(F_Zelem), nopass, pointer :: FuncZmn => null() !< Kernels Defined in Fortran: procedure pointer to the user-supplied derived type for computing one element of Z
        procedure(F_Zelem_MD), nopass, pointer :: FuncZmn_MD => null() !< Kernels Defined in Fortran: procedure pointer to the user-supplied derived type for computing one element of Z (as tensors)
        procedure(F_Dist), nopass, pointer :: FuncDistmn => null() !< Kernels Defined in Fortran: procedure pointer to the user-supplied derived type for computing distance between one row and one column
        procedure(F_Compressibility), nopass, pointer :: FuncNearFar => null() !< Kernels Defined in Fortran: procedure pointer to the user-supplied derived type for determining whether a block in Z (after permutation) is compressible or not
        procedure(F_Zelem_block), nopass, pointer :: FuncZmnBlock => null() !< Kernels Defined in Fortran: procedure pointer to the user-supplied derived type for computing a list of intersection of indices from Z (data layout needs to be provided)
        procedure(F_Zelem_MD_block), nopass, pointer :: FuncZmnBlock_MD => null() !< Kernels Defined in Fortran: procedure pointer to the user-supplied derived type for computing a list of intersection of indices from Z (data layout needs to be provided) (as tensors)
        procedure(F_HMatVec), nopass, pointer :: FuncHMatVec => null() !< Kernels Defined in Fortran: procedure pointer to the user-supplied derived type for computing matvec of Z
        procedure(F_HMatVec_MD), nopass, pointer :: FuncHMatVec_MD => null() !< Kernels Defined in Fortran: procedure pointer to the user-supplied derived type for computing matvec of Z

        type(c_ptr), pointer :: C_QuantApp => null() !< Kernels Defined in C: c_pointer to the user-supplied object for computing one element of Z
        type(c_funptr), pointer :: C_FuncZmn => null() !< Kernels Defined in C: c_function_pointer to the user-supplied function for computing one element of Z
        type(c_funptr), pointer :: C_FuncZmn_MD => null() !< Kernels Defined in C: c_function_pointer to the user-supplied function for computing one element of Z (as tensors)
        type(c_funptr), pointer :: C_FuncDistmn => null() !< Kernels Defined in C: c_function_pointer to the user-supplied function for computing distance between one row and one column
        type(c_funptr), pointer :: C_FuncNearFar => null() !< Kernels Defined in C: c_function_pointer to the user-supplied function for determine whether a block in Z is compressible or not
        type(c_funptr), pointer :: C_FuncNearFar_MD => null() !< Kernels Defined in C: c_function_pointer to the user-supplied function for determine whether a block in Z (as tensors) is compressible or not
        type(c_funptr), pointer :: C_FuncZmnBlock => null() !< Kernels Defined in C: c_function_pointer to the user-supplied function for computing a list of intersection of indices from Z (data layout needs to be provided)
        type(c_funptr), pointer :: C_FuncZmnBlock_MD => null() !< Kernels Defined in C: c_function_pointer to the user-supplied function for computing a list of intersection of indices from Z (data layout needs to be provided) (as tensors)
        type(c_funptr), pointer :: C_FuncHMatVec => null() !< Kernels Defined in C: procedure pointer to the user-supplied derived type for computing matvec of Z
        type(c_funptr), pointer :: C_FuncHPreconMatVec => null() !< Kernels Defined in C: procedure pointer to the user-supplied derived type for applying a preconditioner
        type(c_funptr), pointer :: C_FuncHMatVec_MD => null() !< Kernels Defined in C: procedure pointer to the user-supplied derived type for computing matvec of Z
        type(c_funptr), pointer :: C_FuncHPreconMatVec_MD => null() !< Kernels Defined in C: procedure pointer to the user-supplied derived type for applying a tensor preconditioner
        type(c_funptr), pointer :: C_FuncBMatVec => null() !< Kernels Defined in C: procedure pointer to the user-supplied derived type for computing matvec of a block
    end type kernelquant

    type quant_bmat
        type(Bmatrix), pointer::bmat !< Use this metadata in blocked element extraction
        type(mesh), pointer::msh   !< Use this metadata in blocked element extraction
        type(mesh), pointer::msh_md(:)   !< Use this metadata in tensor matvecs
        type(proctree), pointer::ptree !< Use this metadata in blocked element extraction
        type(Hstat), pointer::stats !< Use this metadata in blocked element extraction
        type(Hoption), pointer::option !< Use this metadata in blocked element extraction
        type(kernelquant), pointer::ker !< Use this metadata in blocked element extraction
        type(proctree), pointer::ptree_caller => null() !< The caller's process tree when bmat is built on a subset of its ranks (BPACK_ExtractElement_Bridge; bmat, msh, ptree, stats and option then null outside the subset)
    end type quant_bmat

    !>**** a derived type containing a pointer to a block
    type:: block_ptr
        type(matrixblock), pointer::ptr
    end type block_ptr

    !>*** a derived type for a pair of integers
    type:: ipair
        integer i, j
    end type ipair

    !>*** a derived type for constructing a AVL tree for an integer interval and pick indices in a top-down fashion where each pick spans as uniformly as possible and do not duplicate with its ancesters
    type TreeNode
        integer :: key
        integer :: height
        integer :: size
        type(TreeNode), pointer :: left => null(), right => null()
    end type TreeNode



    abstract interface
        subroutine BMatVec(operand, block_o, trans, M, N, num_vect_sub, Vin, ldi, Vout, ldo, a, b, ptree, stats, operand1)
            import :: matrixblock, proctree, Hstat
            implicit none
            class(*)::operand
            class(*), optional::operand1
            type(matrixblock)::block_o
            character trans
            integer M, N, num_vect_sub
            type(proctree)::ptree
            type(Hstat)::stats
            integer ldi, ldo
            DT :: Vin(ldi, *), Vout(ldo, *), a, b
        end subroutine BMatVec

        subroutine Zelem(edge_m, edge_n, value, msh, option, ker)
            import::mesh, Hoption, kernelquant
            implicit none
            integer edge_m, edge_n
            DT value
            type(mesh)::msh
            type(Hoption)::option
            type(kernelquant)::ker
        end subroutine Zelem

        subroutine Zelem_block(nrow, ncol, mrange, nrange, values, msh, option, ker, myflag, passflag, ptree, stats)
            import::mesh, Hoption, kernelquant, proctree, Hstat
            implicit none
            integer nrow, ncol, myflag, passflag
            integer mrange(nrow)
            integer nrange(ncol)
            DT:: values(nrow, ncol)
            type(mesh)::msh
            type(Hoption)::option
            type(Hstat)::stats
            type(kernelquant)::ker
            type(proctree)::ptree
        end subroutine Zelem_block

        !> interface of user-defined element evaluation routine in Fortran. m,n represents indices in natural order
        subroutine F_Zelem(m, n, val, quant)
            import::mesh, kernelquant
            class(*), pointer :: quant
            integer, INTENT(IN):: m, n
            DT::val
        end subroutine F_Zelem


        !> interface of user-defined element evaluation routine in Fortran. m,n represents (multi-dimensional) indices in natural order
        subroutine F_Zelem_MD(Ndim, m, n, val, quant)
            import::mesh, kernelquant
            class(*), pointer :: quant
            integer, INTENT(IN):: Ndim
            integer, INTENT(IN):: m(Ndim), n(Ndim)
            DT::val
        end subroutine F_Zelem_MD


        !> interface of user-defined distance computation routine in Fortran. m,n represents indices in natural order
        subroutine F_Dist(m, n, val, quant)
            import::mesh, kernelquant
            class(*), pointer :: quant
            integer, INTENT(IN):: m, n
            real(kind=8)::val
        end subroutine F_Dist

        !> interface of user-defined compressibility routine in Fortran. groupm,groupn represents groups in the permuted order
        subroutine F_Compressibility(groupm, groupn, val, quant)
            import::mesh, kernelquant
            class(*), pointer :: quant
            integer, INTENT(IN):: groupm, groupn
            integer::val
        end subroutine F_Compressibility

        !> interface of user-defined element extraction routine in Fortran. allrows,allcols represents indices in natural order
        subroutine F_Zelem_block(Ninter, allrows, allcols, alldat_loc, rowidx, colidx, pgidx, Npmap, pmaps, quant)
            class(*), pointer :: quant
            integer:: Ninter
            integer:: allrows(:), allcols(:)
            DT,target::alldat_loc(:)
            integer::colidx(Ninter), rowidx(Ninter), pgidx(Ninter)
            integer::Npmap, pmaps(Npmap, 3)
        end subroutine F_Zelem_block

        !> interface of user-defined element extraction routine in Fortran. allrows,allcols represents (multi-dimensional) indices in natural order
        subroutine F_Zelem_MD_block(Ndim, Ninter, allrows, allcols, alldat_loc, rowidx, colidx, pgidx, Npmap, pmaps, quant)
            integer, INTENT(IN):: Ndim
            class(*), pointer :: quant
            integer:: Ninter
            integer:: allrows(:,:), allcols(:,:)
            DT,target::alldat_loc(:)
            integer::colidx(Ndim,Ninter), rowidx(Ndim,Ninter), pgidx(Ninter)
            integer::Npmap, pmaps(Npmap, 3)
        end subroutine F_Zelem_MD_block


        !> interface of user-defined element evaluation routine in C. m,n represents indices in natural order
        subroutine C_Zelem(m, n, val, quant)
            USE, INTRINSIC :: ISO_C_BINDING
            type(c_ptr) :: quant
            integer(kind=C_INT), INTENT(IN):: m, n
            CBIND_DT::val
        end subroutine C_Zelem


        !> interface of user-defined element evaluation routine in C. m,n represents indices in natural order
        subroutine C_Zelem_MD(Ndim, m, n, val, quant)
            USE, INTRINSIC :: ISO_C_BINDING
            type(c_ptr) :: quant
            integer(kind=C_INT), INTENT(IN):: Ndim
            integer(kind=C_INT), INTENT(IN):: m(Ndim), n(Ndim)
            CBIND_DT::val
        end subroutine C_Zelem_MD


        !> interface of user-defined distance computation routine in C. m,n represents indices in natural order
        subroutine C_Dist(m, n, val, quant)
            USE, INTRINSIC :: ISO_C_BINDING
            type(c_ptr) :: quant
            integer(kind=C_INT), INTENT(IN):: m, n
            real(kind=C_DOUBLE)::val
        end subroutine C_Dist

        !> interface of user-defined distance compressibility routine in C. groupm,groupn represents groups in the permuted order
        subroutine C_Compressibility(groupm, groupn, val, quant)
            USE, INTRINSIC :: ISO_C_BINDING
            type(c_ptr) :: quant
            integer(kind=C_INT), INTENT(IN):: groupm, groupn
            integer(kind=C_INT)::val
        end subroutine C_Compressibility

        !> interface of user-defined distance compressibility routine in C. groupm,groupn represents groups (multi-dimensional) in the permuted order
        subroutine C_Compressibility_MD(Ndim,groupm, groupn, val, quant)
            USE, INTRINSIC :: ISO_C_BINDING
            type(c_ptr) :: quant
            integer, INTENT(IN):: Ndim
            integer(kind=C_INT), INTENT(IN):: groupm(Ndim), groupn(Ndim)
            integer(kind=C_INT)::val
        end subroutine C_Compressibility_MD


        !> interface of user-defined element extraction routine in C. allrows,allcols represents indices in natural order
        subroutine C_Zelem_block(Ninter, Nallrows, Nallcols, Nalldat_loc, allrows, allcols, alldat_loc, rowidx, colidx, pgidx, Npmap, pmaps, quant)
            USE, INTRINSIC :: ISO_C_BINDING
            type(c_ptr) :: quant
            integer(kind=C_INT64_T):: Nalldat_loc
            integer(kind=C_INT):: Ninter, Nallrows, Nallcols
            integer(kind=C_INT):: allrows(Nallrows), allcols(Nallcols)
            CBIND_DT,target::alldat_loc(Nalldat_loc)
            integer(kind=C_INT)::colidx(Ninter), rowidx(Ninter), pgidx(Ninter)
            integer(kind=C_INT)::Npmap, pmaps(Npmap, 3)
        end subroutine C_Zelem_block

        !> interface of user-defined element extraction routine in C. allrows,allcols represents (multi-dimensional) indices in natural order
        subroutine C_Zelem_MD_block(Ndim, Ninter, Nrow_max, Ncol_max, Nalldat_loc, allrows, allcols, alldat_loc, rowidx, colidx, pgidx, Npmap, pmaps, quant)
            USE, INTRINSIC :: ISO_C_BINDING
            type(c_ptr) :: quant
            integer(kind=C_INT64_T):: Nalldat_loc
            integer(kind=C_INT):: Ndim, Ninter, Nrow_max, Ncol_max
            integer(kind=C_INT):: allrows(Nrow_max,Ndim), allcols(Ncol_max,Ndim)
            CBIND_DT,target::alldat_loc(Nalldat_loc)
            integer(kind=C_INT)::colidx(Ndim,Ninter), rowidx(Ndim,Ninter), pgidx(Ninter)
            integer(kind=C_INT)::Npmap, pmaps(Npmap, 3)
        end subroutine C_Zelem_MD_block


        subroutine HMatVec(trans, M, N, num_vect, Vin, Vout, ker)
            import::mesh, kernelquant, proctree, Hstat
            implicit none
            integer, INTENT(IN):: M, N, num_vect
            DT::Vin(:, :), Vout(:, :)
            type(kernelquant)::ker
            character trans
        end subroutine HMatVec

        subroutine HMatVec_MD(Ndim, trans, M, N, num_vect, Vin, Vout, ker)
            import::mesh, kernelquant, proctree, Hstat
            implicit none
            integer Ndim
            integer, INTENT(IN):: M(Ndim), N(Ndim), num_vect
            DT::Vin(:, :), Vout(:, :)
            type(kernelquant)::ker
            character trans
        end subroutine HMatVec_MD



        !> interface of user-defined HODLR/HODBF/H-LR/H-BF MatVec routine in Fortran.
        subroutine F_HMatVec(trans, M, N, num_vect, Vin, Vout, quant)
            import::mesh, proctree, Hstat
            class(*), pointer :: quant
            integer, INTENT(IN):: M, N, num_vect
            DT::Vin(:, :), Vout(:, :)
            character trans
        end subroutine F_HMatVec


        !> interface of user-defined HODLR/HODBF/H-LR/H-BF MatVec (tensor) routine in Fortran.
        subroutine F_HMatVec_MD(Ndim,trans, M, N, num_vect, Vin, Vout, quant)
            import::mesh, proctree, Hstat
            integer Ndim
            class(*), pointer :: quant
            integer, INTENT(IN):: M(Ndim), N(Ndim), num_vect
            DT::Vin(:, :), Vout(:, :)
            character trans
        end subroutine F_HMatVec_MD


        !> interface of user-defined HODLR/HODBF/H-LR/H-BF MatVec routine in C.
        subroutine C_HMatVec(trans, Nin, Nout, num_vect, Vin, Vout, quant)
            USE, INTRINSIC :: ISO_C_BINDING
            import::mesh, proctree, Hstat
            type(c_ptr) :: quant
            integer(kind=C_INT), INTENT(IN):: Nin, Nout, num_vect
            CBIND_DT::Vin(Nin, num_vect), Vout(Nout, num_vect)
            type(mesh)::msh
            type(proctree)::ptree
            type(Hstat)::stats
            character(kind=c_char, len=1) :: trans(*)
        end subroutine C_HMatVec


        !> interface of user-defined HODLR/HODBF/H-LR/H-BF MatVec (tensor) routine in C.
        subroutine C_HMatVec_MD(Ndim, trans, Nin, Nout, num_vect, Vin, Vout, quant)
            USE, INTRINSIC :: ISO_C_BINDING
            import::mesh, proctree, Hstat
            integer Ndim
            type(c_ptr) :: quant
            integer(kind=C_INT), INTENT(IN):: Nin(Ndim), Nout(Ndim), num_vect
            CBIND_DT::Vin(product(Nin), num_vect), Vout(product(Nout), num_vect)
            type(mesh)::msh(Ndim)
            type(proctree)::ptree
            type(Hstat)::stats
            character(kind=c_char, len=1) :: trans(*)
        end subroutine C_HMatVec_MD

        !> interface of user-defined Block MatVec routine in C.
        subroutine C_BMatVec(trans, Nin, Nout, num_vect, Vin, Vout, quant, a, b)
            USE, INTRINSIC :: ISO_C_BINDING
            type(c_ptr) :: quant
            character(kind=c_char, len=1) :: trans(*)
            integer(kind=C_INT), INTENT(IN):: Nin, Nout, num_vect
            CBIND_DT :: Vin(Nin, num_vect), Vout(Nout, num_vect), a, b
        end subroutine C_BMatVec

    end interface

    !>*** need to further work on the following:
    real(kind=8)::time_tmp,time_tmp1,time_tmp2,time_tmp3,time_tmp4,time_tmp5

    ! integer,allocatable:: basis_group_pre(:,:)
contains

    !> deallocate all entries of an iarray
    subroutine iarray_finalizer(lst)
        implicit none
        type(iarray):: lst
        if (allocated(lst%dat)) deallocate (lst%dat)
        lst%idx = 0
        lst%num_nods = 0
    end subroutine iarray_finalizer
end module BPACK_DEFS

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

!> @file BPACK_structure.f90
!> @brief High-level subroutines involving the hierarchical structures of BPACK (H/HODBF/HODLR/HSS-BF) matrices



#include "ButterflyPACK_config.fi"
module BPACK_structure
   use BPACK_Utilities
   use BPACK_DEFS
   use MISC_Utilities
   use BPACK_GPU, only: c_bpack_env_trace

   !>**** the k-nearest-neighbour lists of a distributed64 matrix (C_BPACK_wrapper.cpp): the points'
   !> dimension and coordinates by ranges of the tree order, the lists' window, and lists by tree index
   interface
      integer(c_int) function c_bpack_dist64_point_dimension(dist64) bind(c, name="c_bpack_dist64_point_dimension")
         use iso_c_binding
         type(c_ptr), value :: dist64
      end function c_bpack_dist64_point_dimension
      subroutine c_bpack_dist64_fetch_coordinates(dist64, nranges, first, count, xyz) bind(c, name="c_bpack_dist64_fetch_coordinates")
         use iso_c_binding
         type(c_ptr), value :: dist64
         integer(c_int), value :: nranges
         integer(c_int64_t) :: first(*), count(*)
         real(c_double) :: xyz(*)
      end subroutine c_bpack_dist64_fetch_coordinates
      subroutine c_bpack_dist64_set_knn(dist64, knn, nloc, lists) bind(c, name="c_bpack_dist64_set_knn")
         use iso_c_binding
         type(c_ptr), value :: dist64
         integer(c_int), value :: knn, nloc
         integer(c_int) :: lists(*)
      end subroutine c_bpack_dist64_set_knn
      subroutine c_bpack_dist64_fetch_knn(dist64, n, edges, lists) bind(c, name="c_bpack_dist64_fetch_knn")
         use iso_c_binding
         type(c_ptr), value :: dist64
         integer(c_int), value :: n
         integer(c_int) :: edges(*), lists(*)
      end subroutine c_bpack_dist64_fetch_knn
   end interface

contains

! far is returning 1, near if returning 0
   integer function near_or_far_user(group_m, group_n, msh, option, ker, para)
      implicit none
      type(mesh)::msh
      type(Hoption)::option
      type(kernelquant)::ker
      integer group_m, group_n
      real*8 para
      procedure(F_Compressibility), POINTER :: proc1
      procedure(C_Compressibility), POINTER :: proc1_c

      if (option%nogeo == 0 .or. option%nogeo == 4) then  ! geometrical information is provided
         near_or_far_user = near_or_far_geo(group_m, group_n, msh, option, ker, para)
      else if (option%nogeo == 1) then ! no geometrical information is provided, ! only return 0 for self elements
         if (group_m == group_n) then
            near_or_far_user = 0
         else
            near_or_far_user = 1
         endif
      else if (option%nogeo == 2) then  ! no geometrical information is provided, but user provides a compressibility function
         if (option%cpp == 1) then
            call c_f_procpointer(ker%C_FuncNearFar, proc1_C)
            call proc1_C(group_m, group_n, near_or_far_user, ker%C_QuantApp)
         else
            proc1 => ker%FuncNearFar
            call proc1(group_m, group_n, near_or_far_user, ker%QuantApp)
         endif
      endif

   end function near_or_far_user

! far is returning 1, near if returning 0
   integer function near_or_far_geo(group_m, group_n, msh, option, ker, para)
      implicit none

      type(mesh)::msh
      type(Hoption)::option
      type(kernelquant)::ker
      integer group_m, group_n, farblock, level
      integer i, j, ii, jj, kk
      real*8 dis, rad1, rad2, para, dis0
      real*8, allocatable:: a(:), b(:), a_ext(:)
      integer Dimn

      Dimn = size(msh%basis_group(group_m)%center, 1)
      allocate (a(Dimn))
      allocate (b(Dimn))
      do i = 1, Dimn
         a(i) = msh%basis_group(group_m)%center(i)
         b(i) = msh%basis_group(group_n)%center(i)
      enddo

      rad1 = msh%basis_group(group_m)%radius
      rad2 = msh%basis_group(group_n)%radius


      if(option%per_geo==0)then
         dis = 0d0
         do i = 1, Dimn
            dis = dis + (a(i) - b(i))**2
         enddo
         dis = sqrt(dis)
      else
         call assert(Dimn<=3,'periodic domains not yet supported for Dimn>3')
         allocate (a_ext(Dimn))
         a_ext = a
         dis = BPACK_Bigvalue
         if(Dimn==1)then
            do ii=-1,1
               a_ext(1) = a(1) + ii*option%periods(1)
               dis0 = 0d0
               do i = 1, Dimn
                  dis0 = dis0 + (a_ext(i) - b(i))**2
               enddo
               dis0 = sqrt(dis0)
               dis = min(dis,dis0)
            enddo
         elseif(Dimn==2)then
            do ii=-1,1
            do jj=-1,1
               a_ext(1) = a(1) + ii*option%periods(1)
               a_ext(2) = a(2) + jj*option%periods(2)
               dis0 = 0d0
               do i = 1, Dimn
                  dis0 = dis0 + (a_ext(i) - b(i))**2
               enddo
               dis0 = sqrt(dis0)
               dis = min(dis,dis0)
            enddo
            enddo
         elseif(Dimn==3)then
            do ii=-1,1
            do jj=-1,1
            do kk=-1,1
               a_ext(1) = a(1) + ii*option%periods(1)
               a_ext(2) = a(2) + jj*option%periods(2)
               a_ext(3) = a(3) + kk*option%periods(3)
               dis0 = 0d0
               do i = 1, Dimn
                  dis0 = dis0 + (a_ext(i) - b(i))**2
               enddo
               dis0 = sqrt(dis0)
               dis = min(dis,dis0)
            enddo
            enddo
            enddo
         endif
         deallocate(a_ext)
      endif

      ! write(*,*)dis/((rad1+rad2)/2)

      ! if (dis>para*max(rad1,rad2)) then
      if (dis > para*(rad1 + rad2)/2) then
         near_or_far_geo = 1
      else
         near_or_far_geo = 0
      endif
      deallocate (a, b)

   end function near_or_far_geo



! far is returning 1, near if returning 0
   integer function near_or_far_user_MD(group_m, group_n, Ndim, msh, option, ker, para)
      implicit none
      type(Hoption)::option
      type(kernelquant)::ker
      integer Ndim
      integer group_m(Ndim), group_n(Ndim)
      real*8 para
      type(mesh)::msh(Ndim)
      ! procedure(F_Compressibility), POINTER :: proc1
      procedure(C_Compressibility_MD), POINTER :: proc1_c_md

      if (option%nogeo == 0 .or. option%nogeo == 4) then  ! geometrical information is provided
         near_or_far_user_MD = near_or_far_geo_MD(group_m, group_n, Ndim, msh, option, ker, para)
      else if (option%nogeo == 1) then ! no geometrical information is provided, ! only return 0 for self elements
         if (ALL(group_m == group_n)) then
            near_or_far_user_MD = 0
         else
            near_or_far_user_MD = 1
         endif
      else if (option%nogeo == 2) then  ! no geometrical information is provided, but user provides a compressibility function
         if (option%cpp == 1) then
            call c_f_procpointer(ker%C_FuncNearFar_MD, proc1_c_md)
            call proc1_c_md(Ndim, group_m, group_n, near_or_far_user_MD, ker%C_QuantApp)
         else
            ! proc1 => ker%FuncNearFar
            ! call proc1(group_m, group_n, near_or_far_user, ker%QuantApp)
            write(*,*)"near_or_far_user_MD with nogeo=2 has not been implemented in the Fortran interface"
            stop
         endif
      endif

   end function near_or_far_user_MD


! far is returning 1, near if returning 0
   integer function near_or_far_geo_MD(group_m, group_n, Ndim, msh, option, ker, para)
      implicit none
      integer Ndim
      type(mesh)::msh(Ndim)
      type(Hoption)::option
      type(kernelquant)::ker
      integer group_m(Ndim), group_n(Ndim), farblock, level
      integer i, j, ii, jj, kk
      real*8 dis, rad1, rad2, para, dis0
      real*8, allocatable:: a(:), b(:), a_ext(:)
      integer Dimn

      Dimn = Ndim
      allocate (a(Dimn))
      allocate (b(Dimn))
      rad1 = 0d0
      rad2 = 0d0
      do i = 1, Dimn
         a(i) = msh(i)%basis_group(group_m(i))%center(1)
         b(i) = msh(i)%basis_group(group_n(i))%center(1)
         rad1 = rad1 + msh(i)%basis_group(group_m(i))%radius**2d0
         rad2 = rad2 + msh(i)%basis_group(group_n(i))%radius**2d0
      enddo
      rad1 = rad1**(1d0/2)
      rad2 = rad2**(1d0/2)

      if(option%per_geo==0)then
         dis = 0d0
         do i = 1, Dimn
            dis = dis + (a(i) - b(i))**2
         enddo
         dis = dis**(1d0/2)
      elseif(option%per_geo==2)then
         dis =1e30 ! no inadmissible blocks
      else
         write(*,*)'periodic geometry has not been implemented for near_or_far_geo_MD'
         stop
      endif

      ! write(*,*)dis/((rad1+rad2)/2)

      ! if (dis>para*max(rad1,rad2)) then
      if (dis > para*(rad1 + rad2)/2) then
         near_or_far_geo_MD = 1
      else
         near_or_far_geo_MD = 0
      endif
      deallocate (a, b)

   end function near_or_far_geo_MD



   real(kind=8) function distance_user(edgem, edgen, ker, msh, option, ptree, stats)

      implicit none

      integer edgem, edgen
      real(kind=8) dis
      integer i, j
      integer Dimn
      type(mesh)::msh
      type(kernelquant)::ker
      type(Hoption)::option
      type(proctree)::ptree
      type(Hstat)::stats
      procedure(F_Dist), POINTER :: proc1
      procedure(C_Dist), POINTER :: proc1_c

      if (option%nogeo == 0 .or. option%nogeo == 4) then  ! geometrical information is provided
         distance_user = distance_geo(edgem, edgen, ker, msh, option, ptree, stats)
      else if (option%nogeo == 1) then ! no geometrical information is provided
         if (option%xyzsort == TM_GRAM) then ! try gram distance
            distance_user = distance_gram(edgem, edgen, ker, msh, option, ptree, stats)
         else                  ! only return 0 for self elements
            if (edgem == edgen) then
               distance_user = 0d0
            else
               distance_user = 1d0
            endif
         endif
      else if (option%nogeo == 2) then  ! no geometrical information is provided, but user provides a distance function
         if (option%cpp == 1) then
            call c_f_procpointer(ker%C_FuncDistmn, proc1_C)
            call proc1_C(edgem, edgen, distance_user, ker%C_QuantApp)
         else
            proc1 => ker%FuncDistmn
            call proc1(edgem, edgen, distance_user, ker%QuantApp)
         endif
      endif

      return

   end function distance_user

   real(kind=8) function distance_geo(edgem, edgen, ker, msh, option, ptree, stats)

   implicit none

   integer edgem, edgen
   real(kind=8) dis
   integer i, j
   integer Dimn
   type(mesh)::msh
   type(kernelquant)::ker
   type(Hoption)::option
   type(proctree)::ptree
   type(Hstat)::stats

   call assert(allocated(msh%xyz), 'xyz is not allocated in distance_geo')
   Dimn = size(msh%xyz, 1)

   dis = 0d0
   do i = 1, Dimn
      dis = dis + (msh%xyz(i, edgem) - msh%xyz(i, edgen))**2
   enddo

   distance_geo = dis

   return

end function distance_geo

!>**** l2 gram distance^2 between element edgem and edgen is
!     defined as: Re{Z_ii+Z_jj-Z_ij-Z_ji} for SPD, HPD, general symmetric real, and hermitian matrices
!     undefined otherwise
!>**** angular gram distance^2 is
!     defined as 1-Z_ij^2/(Z_iiZ_jj)
!     undefined otherwise
!     Use with caution !!!
   real(kind=8) function distance_gram(edgem, edgen, ker, msh, option, ptree, stats)

      implicit none

      integer edgem, edgen, passflag, rows(1), cols(1)
      type(mesh)::msh
      type(Hoption)::option
      type(Hstat)::stats
      type(proctree)::ptree
      type(kernelquant)::ker
      DT r1(1, 1), r2(1, 1), r3(1, 1), r4(1, 1)

      rows(1) = edgem
      cols(1) = edgen

! l2 distance
#if 0
      call element_Zmn_block_user(1, 1, rows, rows, r1, msh, option, ker, 0, passflag, ptree, stats)
      call element_Zmn_block_user(1, 1, cols, cols, r2, msh, option, ker, 0, passflag, ptree, stats)
      call element_Zmn_block_user(1, 1, rows, cols, r3, msh, option, ker, 0, passflag, ptree, stats)
      call element_Zmn_block_user(1, 1, cols, rows, r4, msh, option, ker, 0, passflag, ptree, stats)
      distance_gram = dble(r1(1, 1) + r2(1, 1) - r3(1, 1) - r4(1, 1))
! angular distance
#else
      call element_Zmn_block_user(1, 1, rows, rows, r1, msh, option, ker, 0, passflag, ptree, stats)
      call element_Zmn_block_user(1, 1, cols, cols, r2, msh, option, ker, 0, passflag, ptree, stats)
      call element_Zmn_block_user(1, 1, rows, cols, r3, msh, option, ker, 0, passflag, ptree, stats)
      distance_gram = dble(1d0 - r3(1, 1)**2d0/(r1(1, 1)*r2(1, 1)))
#endif
      return

   end function distance_gram

!>**** l2 gram distance^2 between element edgem and edgen is
!     defined as: Re{Z_ii+Z_jj-Z_ij-Z_ji} for SPD, HPD, general symmetric real, and hermitian matrices
!     undefined otherwise
!>**** angular gram distance^2 is
!     defined as 1-Z_ij^2/(Z_iiZ_jj)
!     undefined otherwise
!     Use with caution !!!
   subroutine distance_gram_block(nrow, ncol, rows, cols, dists, ker, msh, option, ptree, stats)

      implicit none

      integer nrow, ncol, ii, jj
      integer edgem, edgen, passflag, rows(nrow), cols(ncol), onerow(1), onecol(1)
      type(mesh)::msh
      type(Hoption)::option
      type(Hstat)::stats
      type(proctree)::ptree
      type(kernelquant)::ker
      DT r1(nrow, 1), r2(1, ncol)
      DT r3(nrow, ncol), r4(ncol, nrow)
      real*8:: dists(nrow, ncol)

      do ii = 1, nrow
         onerow(1) = rows(ii)
         call element_Zmn_block_user(1, 1, onerow, onerow, r1(ii, 1), msh, option, ker, 0, passflag, ptree, stats)
      enddo
      do ii = 1, ncol
         onecol(1) = cols(ii)
         call element_Zmn_block_user(1, 1, onecol, onecol, r2(1, ii), msh, option, ker, 0, passflag, ptree, stats)
      enddo
      call element_Zmn_block_user(nrow, ncol, rows, cols, r3, msh, option, ker, 0, passflag, ptree, stats)
      call element_Zmn_block_user(ncol, nrow, cols, rows, r4, msh, option, ker, 0, passflag, ptree, stats)

! l2 distance
#if 0
      do ii = 1, nrow
      do jj = 1, ncol
         dists(ii, jj) = dble(r1(ii, 1) + r2(1, jj) - r3(ii, jj) - r4(jj, ii))
      enddo
      enddo
! angular distance
#else
      do ii = 1, nrow
      do jj = 1, ncol
         dists(ii, jj) = dble(1d0 - r3(ii, jj)**2d0/(r1(ii, 1)*r2(1, jj)))
      enddo
      enddo
#endif
      return

   end subroutine distance_gram_block


   recursive subroutine Hmat_construct_local_tree(blocks, option, stats, msh, ker, ptree, Maxlevel)

      implicit none

      type(matrixblock):: blocks
      type(matrixblock), pointer :: blocks_son
      integer group_m, group_n, i, j, k, level
      type(Hoption)::option
      type(Hstat)::stats
      type(mesh)::msh
      type(kernelquant)::ker
      type(proctree)::ptree
      integer Maxlevel

      group_m = blocks%row_group
      group_n = blocks%col_group
      level = blocks%level

      if (level >= msh%Dist_level .and. near_or_far_user(group_m, group_n, msh, option, ker, option%near_para) == 1) then
         stats%leafs_of_level(level) = stats%leafs_of_level(level) + 1
         blocks%style = 2
         ! blocks%prestyle=2
         ! blocks%data_type=1
      else
         if (level == Maxlevel .or. (msh%Dist_level==level .and. option%format==BLR)) then
            blocks%style = 1
            ! blocks%prestyle=1
            ! blocks%data_type=1
            stats%leafs_of_level(level) = stats%leafs_of_level(level) + 1
         else
            blocks%style = 4
            ! blocks%prestyle=4
            ! blocks%data_type=1
            allocate (blocks%sons(2, 2))
            call LogMemory(stats, SIZEOF(blocks%sons)/1024.0d3)
            do j = 1, 2
               do i = 1, 2
                  blocks%sons(i, j)%level = blocks%level + 1
                  ! blocks%sons(i,j)%father=>blocks
                  blocks%sons(i, j)%row_group = 2*blocks%row_group + i - 1
                  blocks%sons(i, j)%col_group = 2*blocks%col_group + j - 1
                  ! blocks%sons(i,j)%data_type=1

                  if (blocks%sons(i, j)%level > option%LRlevel) then
                     blocks%sons(i, j)%level_butterfly = 0 ! low rank below LRlevel
                  else
                     blocks%sons(i, j)%level_butterfly = min(Maxlevel,option%LRlevel) - blocks%sons(i, j)%level   ! butterfly
                  endif

                  group_m = blocks%sons(i, j)%row_group
                  group_n = blocks%sons(i, j)%col_group
                  if(ptree%pgrp(blocks%pgno)%nproc>1)then
                     if(i==1)then
                        blocks%sons(i, j)%pgno = blocks%pgno*2
                     else
                        blocks%sons(i, j)%pgno = blocks%pgno*2+1
                     endif
                  else
                     blocks%sons(i, j)%pgno = blocks%pgno
                  endif
                  blocks%sons(i, j)%M = msh%basis_group(group_m)%tail - msh%basis_group(group_m)%head + 1
                  blocks%sons(i, j)%N = msh%basis_group(group_n)%tail - msh%basis_group(group_n)%head + 1
                  blocks%sons(i, j)%headm = msh%basis_group(group_m)%head
                  blocks%sons(i, j)%headn = msh%basis_group(group_n)%head
                  call ComputeParallelIndices(blocks%sons(i, j), blocks%sons(i, j)%pgno, ptree, msh)

               enddo
            enddo
            blocks_son => blocks%sons(1, 1)
            call Hmat_construct_local_tree(blocks_son, option, stats, msh, ker, ptree, Maxlevel)
            blocks_son => blocks%sons(2, 1)
            call Hmat_construct_local_tree(blocks_son, option, stats, msh, ker, ptree, Maxlevel)
            blocks_son => blocks%sons(1, 2)
            call Hmat_construct_local_tree(blocks_son, option, stats, msh, ker, ptree, Maxlevel)
            blocks_son => blocks%sons(2, 2)
            call Hmat_construct_local_tree(blocks_son, option, stats, msh, ker, ptree, Maxlevel)
         endif
      endif

      return

   end subroutine Hmat_construct_local_tree


   !> The depth of the cluster tree of Nunk points (Cluster_partition's): halve until a leaf holds at most
   !> Nmin_leaf points; at least nlevel_pre levels (a tree from the caller) and the process tree's (each
   !> process at least two leaves); one more when B+ trees need an even count
   integer function BPACK_Tree_Maxlevel(Nunk, nlevel_pre, option, ptree)
      implicit none
      integer Nunk, nlevel_pre
      type(Hoption)::option
      type(proctree)::ptree
      integer level, i, Maxlevel

      level = 0; i = 1
      do while (int(Nunk/i) > option%Nmin_leaf)
         level = level + 1
         i = 2**level
      enddo
      Maxlevel = level
      if (Maxlevel < nlevel_pre) Maxlevel = nlevel_pre

      !!!!! make refinement to make sure Maxlevel>=ptree%nlevel, i.e., one processor handles at least two leaf boxes. This refinement can have performance penalties
      if (Maxlevel < ptree%nlevel) then
         if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) 'warning: too many processes for paralleling leaf boxes, keep refining the tree ...'
         Maxlevel = ptree%nlevel
      endif

      ! the following is needed when bplus is used as bplus only support even number of levels for now.
      if (Maxlevel == ptree%nlevel .and. option%lnoBP < Maxlevel) then
         Maxlevel = ptree%nlevel + 1
      endif
      BPACK_Tree_Maxlevel = Maxlevel
   end function BPACK_Tree_Maxlevel

   !> The format's matrix of a tree of Maxlevel levels
   subroutine BPACK_Allocate_Format(bmat, option, Maxlevel)
      implicit none
      type(Bmatrix)::bmat
      type(Hoption)::option
      integer Maxlevel

      select case (option%format)
      case (HODLR)
         allocate (bmat%ho_bf)
         bmat%ho_bf%Maxlevel = Maxlevel
      case (HMAT,BLR)
         allocate (bmat%h_mat)
         bmat%h_mat%Maxlevel = Maxlevel
      case (HSS)
         allocate (bmat%hss_bf)
         bmat%hss_bf%Maxlevel = Maxlevel
      end select
      bmat%Maxlevel=Maxlevel
   end subroutine BPACK_Allocate_Format

   !> The group ranges of a tree of Nunk points and Maxlevel levels, as Cluster_partition sets them (group 1
   !> is 1..Nunk, a group's first child its first int((head+tail)/2)-head+1 indices): they do not depend on
   !> the points.  Refuses an empty group, as Cluster_partition does.
   subroutine BPACK_Tree_Group_Ranges(Nunk, Maxlevel, heads, tails)
      implicit none
      integer Nunk, Maxlevel
      integer heads(2**(Maxlevel + 1) - 1), tails(2**(Maxlevel + 1) - 1)
      integer level, group

      heads(1) = 1
      tails(1) = Nunk
      do level = 0, Maxlevel - 1
         do group = 2**level, 2**(level + 1) - 1
            call BPACK_require(tails(group) /= heads(group), 'detected zero-sized group, try larger leafsizes or smaller MPI counts')
            heads(2*group) = heads(group)
            tails(2*group) = int((heads(group) + tails(group))/2)
            heads(2*group + 1) = tails(2*group) + 1
            tails(2*group + 1) = tails(group)
         enddo
      enddo
   end subroutine BPACK_Tree_Group_Ranges

   !> Every process's range of the tree order (msh%idxs, msh%idxe as the format's structuring sets them:
   !> HODLR_structuring and HSS_structuring through ComputeParallelIndices of the root block, Hmat_structuring
   !> by the leaves' process groups), for a tree of Nunk points and Maxlevel levels.  A process without
   !> indices gets Hmat_structuring's empty range (idxs > idxe).  ranges(1:2, p+1): process p's idxs, idxe.
   subroutine BPACK_Tree_Ranges(Nunk, Maxlevel, option, ptree, ranges)
      implicit none
      integer Nunk, Maxlevel
      type(Hoption)::option
      type(proctree)::ptree
      integer ranges(2, ptree%nproc)
      integer, allocatable :: heads(:), tails(:)
      integer level_p, ii, gg, proc, group, group_tmp(1)

      allocate (heads(2**(Maxlevel + 1) - 1), tails(2**(Maxlevel + 1) - 1))
      call BPACK_Tree_Group_Ranges(Nunk, Maxlevel, heads, tails)
      ranges(1, :) = 1000000000
      ranges(2, :) = -1000000000
      select case (option%format)
      case (HODLR, HSS)
         level_p = ptree%nlevel - 1
         call BPACK_require(Maxlevel >= level_p, 'too many process sharing this group')
         do ii = 1, 2**level_p
            gg = 2**level_p + ii - 1
            proc = ptree%pgrp(2**level_p + ii - 1)%head - ptree%pgrp(1)%head
            ranges(1, proc + 1) = min(ranges(1, proc + 1), heads(gg))
            ranges(2, proc + 1) = max(ranges(2, proc + 1), tails(gg))
         enddo
         ! (ComputeParallelIndices' range of a process without groups: N + 1 .. -N - 1)
         do proc = 1, ptree%nproc
            if (ranges(1, proc) == 1000000000) then
               ranges(1, proc) = Nunk + 1
               ranges(2, proc) = -Nunk - 1
            endif
         enddo
      case (HMAT, BLR)
         do group = 2**Maxlevel, 2**(Maxlevel + 1) - 1
            group_tmp(1) = group
            proc = ptree%pgrp(GetMshGroup_Pgno(ptree, 1, group_tmp))%head
            ranges(1, proc + 1) = min(ranges(1, proc + 1), heads(group))
            ranges(2, proc + 1) = max(ranges(2, proc + 1), tails(group))
         enddo
      case default
         call BPACK_require(.false., 'BPACK_Tree_Ranges: formats 1, 2, 3 and 5 only')
      end select
      deallocate (heads, tails)
   end subroutine BPACK_Tree_Ranges

   subroutine Cluster_partition(bmat, option, msh, ker, stats, ptree)


      implicit none

      integer Cflag
      integer i, j, ii, jj, iii, jjj, kk
      integer level, edge, node, patch, group, group_m, group_n, col_group, row_group, fidx
      integer blocks
      integer center_edge

      integer index_temp
      DT r1, r2, r3, r4, rr(2, 2)
      integer rows(2), cols(2)
      real(kind=8) a, b, c, d, para, xmax, xmin, ymax, ymin, zmax, zmin, seperator, r, theta, phi, phi_tmp
      real(kind=8) radius, radiusmax, radius2, radiusmax2
      real(kind=8), allocatable:: xyzrange(:), xyzmin(:), xyzmax(:), auxpoint(:), groupcenter(:)
      real(kind=8), allocatable :: distance(:), array(:, :), dist_gram(:, :)
      integer level_c, sortdirec, mm, phi_end, Ninfo_edge, ind_i, ind_j
      real(kind=8) t1, t2
      integer Maxgroup, nlevel_pre, passflag
      character(len=1024)  :: strings
      integer, allocatable :: order(:), edge_temp(:), map_temp(:)
      integer dimn, groupsize, idxstart, Nsmp
      type(Hoption)::option
      type(Hstat)::stats
      type(Bmatrix)::bmat
      integer Maxlevel, Maxgrp
      type(mesh)::msh
      type(kernelquant)::ker
      type(proctree)::ptree
      integer, allocatable:: perms(:), rows_gram(:), cols_gram(:)
      integer Navr, Bidxs, Bidxe, ierr

      !>*************Initialize permutation vector ********
      allocate (msh%new2old(msh%Nunk))
      call LogMemory(stats, SIZEOF(msh%new2old)/1024.0d3)
      do ii = 1, msh%Nunk
         msh%new2old(ii) = ii
      end do

      !>************Compute Maxlevel of BPACK tree*******************
      nlevel_pre = 0
      if (allocated(msh%pretree)) then
         nlevel_pre = ceiling_safe(log(dble(size(msh%pretree, 1)))/log(2d0))
      endif
      Maxlevel = BPACK_Tree_Maxlevel(msh%Nunk, nlevel_pre, option, ptree)
      call BPACK_Allocate_Format(bmat, option, Maxlevel)

      !>************** check whether the sorting option is valid
      if (Maxlevel > nlevel_pre) then
         if (.not. allocated(msh%xyz)) then
            if (option%xyzsort == CKD .or. option%xyzsort == TM) then
               write (*, *) 'Geometrical information is not provided. Try use NATRUAL or TM_GRAM ordering'
               stop
            endif
         endif

         if (option%xyzsort == TM_GRAM) then
            call random_number(a)
            ind_i = floor_safe(a*(msh%Nunk - 1)) + 1
            rows(1) = ind_i
            cols(1) = ind_i
            ind_j = ind_i
            do while (ind_i == ind_j)
               call random_number(a)
               ind_j = floor_safe(a*(msh%Nunk - 1)) + 1
            enddo
            rows(2) = ind_j
            cols(2) = ind_j
            call element_Zmn_block_user(2, 2, rows, cols, rr, msh, option, ker, 0, passflag, ptree, stats)
            if (abs(aimag(cmplx(rr(1, 1), kind=8))) > BPACK_SafeUnderflow .or. abs(aimag(cmplx(rr(2, 2), kind=8))) > BPACK_SafeUnderflow .or. abs(rr(1, 2) - conjg(cmplx(rr(2, 1), kind=8))) > abs(rr(1, 2))*BPACK_SafeEps) then
               write (*, *) 'Matrix not hermitian. The gram distance is undefined'
            endif
         endif
      endif

      !>***************************************************

      Maxgroup = 2**(Maxlevel + 1) - 1
      msh%Maxgroup = Maxgroup
      allocate (msh%basis_group(Maxgroup))
      call LogMemory(stats, SIZEOF(msh%basis_group)/1024.0d3)

      if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) ''
      if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) 'Maxlevel_for_blocks:', Maxlevel
      if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) 'N_leaf:', int(msh%Nunk/(2**Maxlevel))
      if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) ''
      if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) 'Constructing basis groups...'

      dimn = 0
      if (allocated(msh%xyz)) Dimn = size(msh%xyz, 1)
      if (dimn > 0) then
         allocate (xyzrange(dimn))
         allocate (xyzmin(dimn))
         allocate (xyzmax(dimn))
         allocate (auxpoint(dimn))
         allocate (groupcenter(dimn))
      endif

      !>**** construct the top few levels whose ordering is provided by the user
      msh%basis_group(1)%head = 1; msh%basis_group(1)%tail = msh%Nunk
      do level = nlevel_pre, 0, -1
         idxstart = 1
         do group = 2**level, 2**(level + 1) - 1
            ! msh%basis_group(group)%level=level

            if (level == nlevel_pre) then
               if (nlevel_pre == 0) then
                  groupsize = msh%Nunk
               else
                  groupsize = msh%pretree(group - 2**nlevel_pre + 1)
               endif
               call assert(groupsize > 0, 'zero leafsize may not be handled')
               msh%basis_group(group)%head = idxstart
               msh%basis_group(group)%tail = idxstart + groupsize - 1
               idxstart = idxstart + groupsize
            else
               msh%basis_group(group)%head = msh%basis_group(2*group)%head
               msh%basis_group(group)%tail = msh%basis_group(2*group + 1)%tail
            endif

            !>***** the following is needed for the near_or_far function in H matrix, this needs to be improved
            if (allocated(msh%xyz)) then
               Dimn = size(msh%xyz, 1)
               groupcenter(1:dimn) = 0.0d0
               do edge = msh%basis_group(group)%head, msh%basis_group(group)%tail
                  do ii = 1, dimn
                     groupcenter(ii) = groupcenter(ii) + msh%xyz(ii, msh%new2old(edge))
                  enddo
               enddo
               do ii = 1, dimn
                  groupcenter(ii) = groupcenter(ii)/(msh%basis_group(group)%tail - msh%basis_group(group)%head + 1)
               enddo

               radiusmax = 0.
               do edge = msh%basis_group(group)%head, msh%basis_group(group)%tail
                  radius = 0
                  do ii = 1, dimn
                     radius = radius + (msh%xyz(ii, msh%new2old(edge)) - groupcenter(ii))**2
                  enddo
                  radius = sqrt(radius)
                  if (radius > radiusmax) then
                     radiusmax = radius
                     center_edge = edge
                  endif
               enddo

               allocate (msh%basis_group(group)%center(dimn))
               msh%basis_group(group)%center = groupcenter
               msh%basis_group(group)%radius = radiusmax
            endif

         enddo
      enddo

      if (ptree%MyID == Main_ID) then

         !>**** if necessary, continue ordering the sub-trees using clustering method specified by option%xyzsort
         do level = nlevel_pre, Maxlevel
            do group = 2**level, 2**(level + 1) - 1
               ! msh%basis_group(group)%level=level

               if (allocated(msh%xyz)) then
               if (.not. allocated(msh%basis_group(group)%center)) then
                  groupcenter(1:dimn) = 0.0d0
                  ! !$omp parallel do default(shared) private(edge,ii) reduction(+:groupcenter)
                  do edge = msh%basis_group(group)%head, msh%basis_group(group)%tail
                     do ii = 1, dimn
                        groupcenter(ii) = groupcenter(ii) + msh%xyz(ii, msh%new2old(edge))
                     enddo
                  enddo
                  ! !$omp end parallel do
                  do ii = 1, dimn
                     groupcenter(ii) = groupcenter(ii)/(msh%basis_group(group)%tail - msh%basis_group(group)%head + 1)
                  enddo

                  radiusmax = 0.
                  do edge = msh%basis_group(group)%head, msh%basis_group(group)%tail
                     radius = 0
                     do ii = 1, dimn
                        radius = radius + (msh%xyz(ii, msh%new2old(edge)) - groupcenter(ii))**2
                     enddo
                     radius = sqrt(radius)
                     if (radius > radiusmax) then
                        radiusmax = radius
                        center_edge = edge
                     endif
                  enddo

                  allocate (msh%basis_group(group)%center(dimn))
                  msh%basis_group(group)%center = groupcenter
                  msh%basis_group(group)%radius = radiusmax
               endif
               endif

               if (option%xyzsort == NATURAL) then !natural ordering
                  mm = msh%basis_group(group)%tail - msh%basis_group(group)%head + 1
                  allocate (distance(mm))
                  do i = msh%basis_group(group)%head, msh%basis_group(group)%tail
                     distance(i - msh%basis_group(group)%head + 1) = dble(i)
                  enddo

               else if (option%xyzsort == CKD) then !msh%xyz sort
                  xyzmin = 1d300
                  xyzmax = -1d300
                  do edge = msh%basis_group(group)%head, msh%basis_group(group)%tail
                     do ii = 1, Dimn
                        xyzmax(ii) = max(xyzmax(ii), msh%xyz(ii, msh%new2old(edge)))
                        xyzmin(ii) = min(xyzmin(ii), msh%xyz(ii, msh%new2old(edge)))
                     enddo
                  enddo
                  xyzrange(1:Dimn) = xyzmax(1:Dimn) - xyzmin(1:Dimn)

                  mm = msh%basis_group(group)%tail - msh%basis_group(group)%head + 1
                  allocate (distance(mm))
                  sortdirec = maxloc(xyzrange(1:Dimn), 1)
                  ! write(*,*)'gaw',sortdirec,xyzrange(1:Dimn)

                  ! ! if(ker%Kernel==EMSURF)then
                  ! if(mod(level,2)==1)then           !!!!!!!!!!!!!!!!!!!!!!!!! note: applys only to plates
                  ! sortdirec=1
                  ! else
                  ! sortdirec=2
                  ! end if
                  ! ! endif
#ifdef HAVE_OPENMP
                  !$omp parallel do default(shared) private(i)
#endif
                  do i = msh%basis_group(group)%head, msh%basis_group(group)%tail
                     distance(i - msh%basis_group(group)%head + 1) = msh%xyz(sortdirec, msh%new2old(i))
                  enddo
#ifdef HAVE_OPENMP
                  !$omp end parallel do
#endif
               else if (option%xyzsort == TM) then !cobblestone sort

                  mm = msh%basis_group(group)%tail - msh%basis_group(group)%head + 1
                  allocate (distance(mm))

                  distance(1:mm) = BPACK_Bigvalue
#ifdef HAVE_OPENMP
                  !$omp parallel do default(shared) private(i)
#endif
                  do i = msh%basis_group(group)%head, msh%basis_group(group)%tail
                     distance(i - msh%basis_group(group)%head + 1) = distance_user(msh%new2old(i), msh%new2old(center_edge), ker, msh, option, ptree, stats)
                  enddo
#ifdef HAVE_OPENMP
                  !$omp end parallel do
#endif
               else if (option%xyzsort == TM_GRAM) then !GRAM-distance-based cobblestone sort

                  Nsmp = min(msh%basis_group(group)%tail - msh%basis_group(group)%head + 1, 50)
                  allocate (perms(msh%basis_group(group)%tail - msh%basis_group(group)%head + 1))
                  call rperm(msh%basis_group(group)%tail - msh%basis_group(group)%head + 1, perms)

                  allocate (dist_gram(msh%basis_group(group)%tail - msh%basis_group(group)%head + 1, Nsmp))
                  allocate (rows_gram(msh%basis_group(group)%tail - msh%basis_group(group)%head + 1))
                  allocate (cols_gram(Nsmp))
                  do edge = msh%basis_group(group)%head, msh%basis_group(group)%tail
                     rows_gram(edge - msh%basis_group(group)%head + 1) = msh%new2old(edge)
                  enddo
                  do ii = 1, Nsmp
                     cols_gram(ii) = msh%new2old(perms(ii) + msh%basis_group(group)%head - 1)
                  enddo
                  call distance_gram_block(msh%basis_group(group)%tail - msh%basis_group(group)%head + 1, Nsmp, rows_gram, cols_gram, dist_gram, ker, msh, option, ptree, stats)

                  radiusmax2 = 0.
                  do edge = msh%basis_group(group)%head, msh%basis_group(group)%tail
                     radius2 = 0
                     do ii = 1, Nsmp  ! take average of distance^2 to Nsmp samples as the distance^2 to the group center
                        radius2 = radius2 + dist_gram(edge - msh%basis_group(group)%head + 1, ii)
                     enddo
                     ! call assert(radius2>0,'radius2<0 cannot take square root')
                     ! radius2 = sqrt(radius2)
                     radius2 = radius2/Nsmp
                     if (radius2 > radiusmax2) then
                        radiusmax2 = radius2
                        center_edge = edge
                     endif
                  enddo
                  deallocate (dist_gram)
                  deallocate (rows_gram)
                  deallocate (cols_gram)

                  mm = msh%basis_group(group)%tail - msh%basis_group(group)%head + 1
                  allocate (distance(mm))

                  distance(1:mm) = BPACK_Bigvalue

                  allocate (dist_gram(msh%basis_group(group)%tail - msh%basis_group(group)%head + 1, 1))
                  allocate (rows_gram(msh%basis_group(group)%tail - msh%basis_group(group)%head + 1))
                  allocate (cols_gram(1))
                  do i = msh%basis_group(group)%head, msh%basis_group(group)%tail
                     rows_gram(i - msh%basis_group(group)%head + 1) = msh%new2old(i)
                  enddo
                  cols_gram = msh%new2old(center_edge)
                  call distance_gram_block(msh%basis_group(group)%tail - msh%basis_group(group)%head + 1, 1, rows_gram, cols_gram, dist_gram, ker, msh, option, ptree, stats)
                  distance = dist_gram(:, 1)
                  deallocate (dist_gram)
                  deallocate (rows_gram)
                  deallocate (cols_gram)

                  deallocate (perms)

               end if

               allocate (order(mm))
               allocate (map_temp(mm))

               call quick_sort(distance, order, mm)
#ifdef HAVE_OPENMP
               !$omp parallel do default(shared) private(ii)
#endif
               do ii = 1, mm
                  map_temp(ii) = msh%new2old(order(ii) + msh%basis_group(group)%head - 1)
               enddo
#ifdef HAVE_OPENMP
               !$omp end parallel do
#endif
#ifdef HAVE_OPENMP
               !$omp parallel do default(shared) private(ii)
#endif
               do ii = 1, mm
                  msh%new2old(ii + msh%basis_group(group)%head - 1) = map_temp(ii)
               enddo
#ifdef HAVE_OPENMP
               !$omp end parallel do
#endif
               deallocate (map_temp)
               deallocate (order)

               deallocate (distance)

               if (level < Maxlevel) then

                  call assert(msh%basis_group(group)%tail /= msh%basis_group(group)%head, 'detected zero-sized group, try larger leafsizes or smaller MPI counts')
                  msh%basis_group(2*group)%head = msh%basis_group(group)%head
                  msh%basis_group(2*group)%tail = int((msh%basis_group(group)%head + msh%basis_group(group)%tail)/2)
                  msh%basis_group(2*group + 1)%head = msh%basis_group(2*group)%tail + 1
                  msh%basis_group(2*group + 1)%tail = msh%basis_group(group)%tail
               endif
            enddo
         enddo
      endif

      call MPI_Bcast(msh%new2old, msh%Nunk, MPI_integer, Main_ID, ptree%Comm, ierr)

      !>**** generate tree structures on other processes
      do level = nlevel_pre, Maxlevel
         do group = 2**level, 2**(level + 1) - 1
            ! msh%basis_group(group)%level=level

            if (allocated(msh%xyz)) then
            if (.not. allocated(msh%basis_group(group)%center)) then
               groupcenter(1:dimn) = 0.0d0
               ! !$omp parallel do default(shared) private(edge,ii) reduction(+:groupcenter)
               do edge = msh%basis_group(group)%head, msh%basis_group(group)%tail
                  do ii = 1, dimn
                     groupcenter(ii) = groupcenter(ii) + msh%xyz(ii, msh%new2old(edge))
                  enddo
               enddo
               ! !$omp end parallel do
               do ii = 1, dimn
                  groupcenter(ii) = groupcenter(ii)/(msh%basis_group(group)%tail - msh%basis_group(group)%head + 1)
               enddo

               radiusmax = 0.
               do edge = msh%basis_group(group)%head, msh%basis_group(group)%tail
                  radius = 0
                  do ii = 1, dimn
                     radius = radius + (msh%xyz(ii, msh%new2old(edge)) - groupcenter(ii))**2
                  enddo
                  radius = sqrt(radius)
                  if (radius > radiusmax) then
                     radiusmax = radius
                  endif
               enddo

               allocate (msh%basis_group(group)%center(dimn))
               msh%basis_group(group)%center = groupcenter
               msh%basis_group(group)%radius = radiusmax
            endif
            endif

            if (option%xyzsort == CKD) then !msh%xyz sort
               xyzmin = 1d300
               xyzmax = -1d300
               do edge = msh%basis_group(group)%head, msh%basis_group(group)%tail
                  do ii = 1, Dimn
                     xyzmax(ii) = max(xyzmax(ii), msh%xyz(ii, msh%new2old(edge)))
                     xyzmin(ii) = min(xyzmin(ii), msh%xyz(ii, msh%new2old(edge)))
                  enddo
               enddo
               xyzrange(1:Dimn) = xyzmax(1:Dimn) - xyzmin(1:Dimn)
               sortdirec = maxloc(xyzrange(1:Dimn), 1)
               seperator = msh%xyz(sortdirec, msh%new2old(int((msh%basis_group(group)%head + msh%basis_group(group)%tail)/2)))
               msh%basis_group(group)%boundary(1) = sortdirec
               msh%basis_group(group)%boundary(2) = seperator
            end if

            if (level < Maxlevel) then
               call assert(msh%basis_group(group)%tail /= msh%basis_group(group)%head, 'detected zero-sized group, try larger leafsizes or smaller MPI counts')
               msh%basis_group(2*group)%head = msh%basis_group(group)%head
               msh%basis_group(2*group)%tail = int((msh%basis_group(group)%head + msh%basis_group(group)%tail)/2)
               msh%basis_group(2*group + 1)%head = msh%basis_group(2*group)%tail + 1
               msh%basis_group(2*group + 1)%tail = msh%basis_group(group)%tail
            endif
         enddo
      enddo

      if (dimn > 0) then
         deallocate (xyzrange)
         deallocate (xyzmin)
         deallocate (xyzmax)
         deallocate (auxpoint)
         deallocate (groupcenter)
      endif

      allocate (msh%old2new(msh%Nunk))
      do ii = 1, msh%Nunk
         msh%old2new(msh%new2old(ii)) = ii
      end do

      ! do ii=1,msh%Nunk
      ! write(110,*)msh%old2new(ii)
      ! enddo

      !>**********Dump the ordering into a file********************************

#if        0
      write (strings, *) Dimn
      do level = 0, Maxlevel
         do group = 2**level, 2**(level + 1) - 1
            do edge = msh%basis_group(group)%head, msh%basis_group(group)%tail
               write (113, '(I5,I8,'//TRIM(strings)//'Es16.8)') level, group, msh%xyz(1:Dimn, msh%new2old(edge))
            enddo
         enddo
      enddo
#endif

      if (option%nogeo == 1 .and. option%knn > 0) then
         if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) "no geometrical information or distance function provided, force option%knn to be 0"
         option%knn = 0
      endif

!>**** construct a list of k-nearest neighbours for each point
      if (option%knn > 0 .and. option%nogeo /= 3 .and. option%nogeo /= 4) then
         call FindKNNs(option, msh, ker, stats, ptree, 1, 1)
      endif

      return

   end subroutine Cluster_partition


   subroutine Cluster_partition_MD(Ndim, bmat, option, msh, ker, stats, ptree)


      implicit none

      integer Cflag
      integer i, j, ii, jj, iii, jjj, kk, Ndim, dim_i, Ns_max
      integer level, edge, node, patch, group, group_m, group_n, col_group, row_group, fidx
      integer blocks
      integer center_edge

      integer index_temp
      DT r1, r2, r3, r4, rr(2, 2)
      integer rows(2), cols(2)
      real(kind=8) a, b, c, d, para, xmax, xmin, ymax, ymin, zmax, zmin, seperator, r, theta, phi, phi_tmp
      real(kind=8) radius, radiusmax, radius2, radiusmax2
      real(kind=8), allocatable:: xyzrange(:), xyzmin(:), xyzmax(:), auxpoint(:), groupcenter(:)
      real(kind=8), allocatable :: distance(:), array(:, :), dist_gram(:, :)
      integer level_c, sortdirec, mm, phi_end, Ninfo_edge, ind_i, ind_j
      real(kind=8) t1, t2
      integer Maxgroup, nlevel_pre, passflag, nlevel_more
      character(len=1024)  :: strings
      integer, allocatable :: order(:), edge_temp(:), map_temp(:)
      integer dimn, groupsize, idxstart, Nsmp
      type(Hoption)::option
      type(Hstat)::stats
      type(Bmatrix)::bmat
      integer Maxlevel, Maxgrp, Maxlevel_init
      real(kind=8) tmp
      type(mesh)::msh(Ndim)
      type(kernelquant)::ker
      type(proctree)::ptree
      integer, allocatable:: perms(:), rows_gram(:), cols_gram(:)
      integer Navr, Bidxs, Bidxe, ierr

      !>*************Initialize permutation vector ********
      Ns_max=0
      do dim_i=1, Ndim
         allocate(msh(dim_i)%new2old(msh(dim_i)%Nunk))
         call LogMemory(stats, SIZEOF(msh(dim_i)%new2old)/1024.0d3)
         do ii = 1, msh(dim_i)%Nunk
            msh(dim_i)%new2old(ii) = ii
         end do
         Ns_max = max(msh(dim_i)%Nunk,Ns_max)
      end do

      !>************Compute Maxlevel of BPACK tree*******************
      nlevel_pre = 0
      level = 0; i = 1
      do while (int(Ns_max/i) > option%Nmin_leaf)
         level = level + 1
         i = 2**level
      enddo
      Maxlevel = level

      if(option%LRlevel==0)then ! YL: should be more careful when LRlevel not equal 0 or some very large number, e.g., 100
         if (Maxlevel*Ndim < ptree%nlevel) then
            if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) 'warning: too many processes for paralleling leaf boxes, keep refining the tree ...'
            do while (Maxlevel*Ndim < ptree%nlevel)
               Maxlevel = Maxlevel +1
            enddo
         endif
      else
         Maxlevel_init = Maxlevel
         tmp = floor_safe(Maxlevel/2d0)*Ndim
         if (tmp+1 < ptree%nlevel) then  !!!! floor_safe(Maxlevel/2d0)*Ndim is the number of parallelism at the middle level of a tensor butterfly of bmat
            if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) 'warning: too many processes for paralleling leaf boxes, keep refining the tree ...'
            nlevel_more = ptree%nlevel-tmp-1
            do i=1,nlevel_more,Ndim
               Maxlevel = Maxlevel + 2 - mod(Maxlevel,2)
            enddo
         endif
         ! HTENSOR: the levels from LRlevel down hold only zero-level butterflies (Tucker-ID) and dense blocks, which are
         ! never split across processes, so refining past LRlevel+1 cannot make a butterfly distributable; it only
         ! shrinks the leaves (1280^3 on 4096 processes got leaf boxes of 5 points). A butterfly that still cannot be
         ! distributed stops in GetLocalBlockRange_MD.
         if (option%format == HTENSOR .and. Maxlevel > max(Maxlevel_init, option%LRlevel + 1)) then
            Maxlevel = max(Maxlevel_init, option%LRlevel + 1)
            if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) 'HTENSOR: tree refinement capped at LRlevel+1, Maxlevel', Maxlevel
         endif
      endif

      select case (option%format)
      case (HSS_MD)
         allocate (bmat%hss_bf_md)
         bmat%hss_bf_md%Maxlevel = Maxlevel
         bmat%hss_bf_md%Ndim = Ndim
         allocate (bmat%hss_bf_md%N(Ndim))
         do dim_i=1,Ndim
            bmat%hss_bf_md%N(dim_i)=msh(dim_i)%Nunk
         enddo
      case (HTENSOR)
         allocate (bmat%h_mat_md)
         bmat%h_mat_md%Maxlevel = Maxlevel
         bmat%h_mat_md%Ndim = Ndim
         allocate (bmat%h_mat_md%N(Ndim))
         do dim_i=1,Ndim
            bmat%h_mat_md%N(dim_i)=msh(dim_i)%Nunk
         enddo
      case default
         write(*,*)'not supported format in Cluster_partition_MD:', option%format
         stop
      end select
      bmat%Maxlevel=Maxlevel

      !>************** check whether the sorting option is valid
      if (Maxlevel > nlevel_pre) then
         if (.not. allocated(msh(1)%xyz)) then
            if (option%xyzsort == CKD .or. option%xyzsort == TM) then
               write (*, *) 'Geometrical information is not provided. Try use NATRUAL or TM_GRAM ordering'
               stop
            endif
         endif
      endif

      !>***************************************************

      Maxgroup = 2**(Maxlevel + 1) - 1
      do dim_i = 1, Ndim
         msh(dim_i)%Maxgroup = Maxgroup
         allocate (msh(dim_i)%basis_group(Maxgroup))
         call LogMemory(stats, SIZEOF(msh(dim_i)%basis_group)/1024.0d3)

         if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) ''
         if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) 'MD dimension:', dim_i
         if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) 'Maxlevel_for_blocks:', Maxlevel
         if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) 'N_leaf:', int(msh(dim_i)%Nunk/(2**Maxlevel))
         if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) ''
         if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) 'Constructing basis groups...'

         dimn = 0
         if (allocated(msh(dim_i)%xyz)) Dimn = size(msh(dim_i)%xyz, 1)
         if (dimn > 0) then
            allocate (xyzrange(dimn))
            allocate (xyzmin(dimn))
            allocate (xyzmax(dimn))
            allocate (auxpoint(dimn))
            allocate (groupcenter(dimn))
         endif

         !>**** construct the top few levels whose ordering is provided by the user
         msh(dim_i)%basis_group(1)%head = 1; msh(dim_i)%basis_group(1)%tail = msh(dim_i)%Nunk
         do level = nlevel_pre, 0, -1
            idxstart = 1
            do group = 2**level, 2**(level + 1) - 1
               ! msh%basis_group(group)%level=level

               if (level == nlevel_pre) then
                  if (nlevel_pre == 0) then
                     groupsize = msh(dim_i)%Nunk
                  else
                     groupsize = msh(dim_i)%pretree(group - 2**nlevel_pre + 1)
                  endif
                  call assert(groupsize > 0, 'zero leafsize may not be handled')
                  msh(dim_i)%basis_group(group)%head = idxstart
                  msh(dim_i)%basis_group(group)%tail = idxstart + groupsize - 1
                  idxstart = idxstart + groupsize
               else
                  msh(dim_i)%basis_group(group)%head = msh(dim_i)%basis_group(2*group)%head
                  msh(dim_i)%basis_group(group)%tail = msh(dim_i)%basis_group(2*group + 1)%tail
               endif

               !>***** the following is needed for the near_or_far function in H matrix, this needs to be improved
               if (allocated(msh(dim_i)%xyz)) then
                  Dimn = size(msh(dim_i)%xyz, 1)
                  groupcenter(1:dimn) = 0.0d0
                  do edge = msh(dim_i)%basis_group(group)%head, msh(dim_i)%basis_group(group)%tail
                     do ii = 1, dimn
                        groupcenter(ii) = groupcenter(ii) + msh(dim_i)%xyz(ii, msh(dim_i)%new2old(edge))
                     enddo
                  enddo
                  do ii = 1, dimn
                     groupcenter(ii) = groupcenter(ii)/(msh(dim_i)%basis_group(group)%tail - msh(dim_i)%basis_group(group)%head + 1)
                  enddo

                  radiusmax = 0.
                  do edge = msh(dim_i)%basis_group(group)%head, msh(dim_i)%basis_group(group)%tail
                     radius = 0
                     do ii = 1, dimn
                        radius = radius + (msh(dim_i)%xyz(ii, msh(dim_i)%new2old(edge)) - groupcenter(ii))**2
                     enddo
                     radius = sqrt(radius)
                     if (radius > radiusmax) then
                        radiusmax = radius
                        center_edge = edge
                     endif
                  enddo

                  allocate (msh(dim_i)%basis_group(group)%center(dimn))
                  msh(dim_i)%basis_group(group)%center = groupcenter
                  msh(dim_i)%basis_group(group)%radius = radiusmax
               endif

            enddo
         enddo

         if (ptree%MyID == Main_ID) then

            !>**** if necessary, continue ordering the sub-trees using clustering method specified by option%xyzsort
            do level = nlevel_pre, Maxlevel
               do group = 2**level, 2**(level + 1) - 1
                  ! msh%basis_group(group)%level=level

                  if (allocated(msh(dim_i)%xyz)) then
                  if (.not. allocated(msh(dim_i)%basis_group(group)%center)) then
                     groupcenter(1:dimn) = 0.0d0
                     ! !$omp parallel do default(shared) private(edge,ii) reduction(+:groupcenter)
                     do edge = msh(dim_i)%basis_group(group)%head, msh(dim_i)%basis_group(group)%tail
                        do ii = 1, dimn
                           groupcenter(ii) = groupcenter(ii) + msh(dim_i)%xyz(ii, msh(dim_i)%new2old(edge))
                        enddo
                     enddo
                     ! !$omp end parallel do
                     do ii = 1, dimn
                        groupcenter(ii) = groupcenter(ii)/(msh(dim_i)%basis_group(group)%tail - msh(dim_i)%basis_group(group)%head + 1)
                     enddo

                     radiusmax = 0.
                     do edge = msh(dim_i)%basis_group(group)%head, msh(dim_i)%basis_group(group)%tail
                        radius = 0
                        do ii = 1, dimn
                           radius = radius + (msh(dim_i)%xyz(ii, msh(dim_i)%new2old(edge)) - groupcenter(ii))**2
                        enddo
                        radius = sqrt(radius)
                        if (radius > radiusmax) then
                           radiusmax = radius
                           center_edge = edge
                        endif
                     enddo

                     allocate (msh(dim_i)%basis_group(group)%center(dimn))
                     msh(dim_i)%basis_group(group)%center = groupcenter
                     msh(dim_i)%basis_group(group)%radius = radiusmax
                  endif
                  endif

                  if (option%xyzsort == NATURAL) then !natural ordering
                     mm = msh(dim_i)%basis_group(group)%tail - msh(dim_i)%basis_group(group)%head + 1
                     allocate (distance(mm))
                     do i = msh(dim_i)%basis_group(group)%head, msh(dim_i)%basis_group(group)%tail
                        distance(i - msh(dim_i)%basis_group(group)%head + 1) = dble(i)
                     enddo

                  else if (option%xyzsort == CKD) then !msh%xyz sort
                     xyzmin = 1d300
                     xyzmax = -1d300
                     do edge = msh(dim_i)%basis_group(group)%head, msh(dim_i)%basis_group(group)%tail
                        do ii = 1, Dimn
                           xyzmax(ii) = max(xyzmax(ii), msh(dim_i)%xyz(ii, msh(dim_i)%new2old(edge)))
                           xyzmin(ii) = min(xyzmin(ii), msh(dim_i)%xyz(ii, msh(dim_i)%new2old(edge)))
                        enddo
                     enddo
                     xyzrange(1:Dimn) = xyzmax(1:Dimn) - xyzmin(1:Dimn)

                     mm = msh(dim_i)%basis_group(group)%tail - msh(dim_i)%basis_group(group)%head + 1
                     allocate (distance(mm))
                     sortdirec = maxloc(xyzrange(1:Dimn), 1)
                     ! write(*,*)'gaw',sortdirec,xyzrange(1:Dimn)

                     ! ! if(ker%Kernel==EMSURF)then
                     ! if(mod(level,2)==1)then           !!!!!!!!!!!!!!!!!!!!!!!!! note: applys only to plates
                     ! sortdirec=1
                     ! else
                     ! sortdirec=2
                     ! end if
                     ! ! endif

                     !$omp parallel do default(shared) private(i)
                     do i = msh(dim_i)%basis_group(group)%head, msh(dim_i)%basis_group(group)%tail
                        distance(i - msh(dim_i)%basis_group(group)%head + 1) = msh(dim_i)%xyz(sortdirec, msh(dim_i)%new2old(i))
                     enddo
                     !$omp end parallel do

                  else if (option%xyzsort == TM) then !cobblestone sort

                     mm = msh(dim_i)%basis_group(group)%tail - msh(dim_i)%basis_group(group)%head + 1
                     allocate (distance(mm))

                     distance(1:mm) = BPACK_Bigvalue
                     !$omp parallel do default(shared) private(i)
                     do i = msh(dim_i)%basis_group(group)%head, msh(dim_i)%basis_group(group)%tail
                        distance(i - msh(dim_i)%basis_group(group)%head + 1) = distance_user(msh(dim_i)%new2old(i), msh(dim_i)%new2old(center_edge), ker, msh(dim_i), option, ptree, stats)
                     enddo
                     !$omp end parallel do
                  end if

                  allocate (order(mm))
                  allocate (map_temp(mm))

                  call quick_sort(distance, order, mm)
                  !$omp parallel do default(shared) private(ii)
                  do ii = 1, mm
                     map_temp(ii) = msh(dim_i)%new2old(order(ii) + msh(dim_i)%basis_group(group)%head - 1)
                  enddo
                  !$omp end parallel do

                  !$omp parallel do default(shared) private(ii)
                  do ii = 1, mm
                     msh(dim_i)%new2old(ii + msh(dim_i)%basis_group(group)%head - 1) = map_temp(ii)
                  enddo
                  !$omp end parallel do
                  deallocate (map_temp)
                  deallocate (order)

                  deallocate (distance)

                  if (level < Maxlevel) then

                     call assert(msh(dim_i)%basis_group(group)%tail /= msh(dim_i)%basis_group(group)%head, 'detected zero-sized group, try larger leafsizes or smaller MPI counts')
                     msh(dim_i)%basis_group(2*group)%head = msh(dim_i)%basis_group(group)%head
                     msh(dim_i)%basis_group(2*group)%tail = int((msh(dim_i)%basis_group(group)%head + msh(dim_i)%basis_group(group)%tail)/2)
                     msh(dim_i)%basis_group(2*group + 1)%head = msh(dim_i)%basis_group(2*group)%tail + 1
                     msh(dim_i)%basis_group(2*group + 1)%tail = msh(dim_i)%basis_group(group)%tail
                  endif
               enddo
            enddo
         endif

         call MPI_Bcast(msh(dim_i)%new2old, msh(dim_i)%Nunk, MPI_integer, Main_ID, ptree%Comm, ierr)

         !>**** generate tree structures on other processes
         do level = nlevel_pre, Maxlevel
            do group = 2**level, 2**(level + 1) - 1
               ! msh%basis_group(group)%level=level

               if (allocated(msh(dim_i)%xyz)) then
               if (.not. allocated(msh(dim_i)%basis_group(group)%center)) then
                  groupcenter(1:dimn) = 0.0d0
                  ! !$omp parallel do default(shared) private(edge,ii) reduction(+:groupcenter)
                  do edge = msh(dim_i)%basis_group(group)%head, msh(dim_i)%basis_group(group)%tail
                     do ii = 1, dimn
                        groupcenter(ii) = groupcenter(ii) + msh(dim_i)%xyz(ii, msh(dim_i)%new2old(edge))
                     enddo
                  enddo
                  ! !$omp end parallel do
                  do ii = 1, dimn
                     groupcenter(ii) = groupcenter(ii)/(msh(dim_i)%basis_group(group)%tail - msh(dim_i)%basis_group(group)%head + 1)
                  enddo

                  radiusmax = 0.
                  do edge = msh(dim_i)%basis_group(group)%head, msh(dim_i)%basis_group(group)%tail
                     radius = 0
                     do ii = 1, dimn
                        radius = radius + (msh(dim_i)%xyz(ii, msh(dim_i)%new2old(edge)) - groupcenter(ii))**2
                     enddo
                     radius = sqrt(radius)
                     if (radius > radiusmax) then
                        radiusmax = radius
                     endif
                  enddo

                  allocate (msh(dim_i)%basis_group(group)%center(dimn))
                  msh(dim_i)%basis_group(group)%center = groupcenter
                  msh(dim_i)%basis_group(group)%radius = radiusmax
               endif
               endif

               if (option%xyzsort == CKD) then !msh%xyz sort
                  xyzmin = 1d300
                  xyzmax = -1d300
                  do edge = msh(dim_i)%basis_group(group)%head, msh(dim_i)%basis_group(group)%tail
                     do ii = 1, Dimn
                        xyzmax(ii) = max(xyzmax(ii), msh(dim_i)%xyz(ii, msh(dim_i)%new2old(edge)))
                        xyzmin(ii) = min(xyzmin(ii), msh(dim_i)%xyz(ii, msh(dim_i)%new2old(edge)))
                     enddo
                  enddo
                  xyzrange(1:Dimn) = xyzmax(1:Dimn) - xyzmin(1:Dimn)
                  sortdirec = maxloc(xyzrange(1:Dimn), 1)
                  seperator = msh(dim_i)%xyz(sortdirec, msh(dim_i)%new2old(int((msh(dim_i)%basis_group(group)%head + msh(dim_i)%basis_group(group)%tail)/2)))
                  msh(dim_i)%basis_group(group)%boundary(1) = sortdirec
                  msh(dim_i)%basis_group(group)%boundary(2) = seperator
               end if

               if (level < Maxlevel) then
                  call assert(msh(dim_i)%basis_group(group)%tail /= msh(dim_i)%basis_group(group)%head, 'detected zero-sized group, try larger leafsizes or smaller MPI counts')
                  msh(dim_i)%basis_group(2*group)%head = msh(dim_i)%basis_group(group)%head
                  msh(dim_i)%basis_group(2*group)%tail = int((msh(dim_i)%basis_group(group)%head + msh(dim_i)%basis_group(group)%tail)/2)
                  msh(dim_i)%basis_group(2*group + 1)%head = msh(dim_i)%basis_group(2*group)%tail + 1
                  msh(dim_i)%basis_group(2*group + 1)%tail = msh(dim_i)%basis_group(group)%tail
               endif
            enddo
         enddo

         if (dimn > 0) then
            deallocate (xyzrange)
            deallocate (xyzmin)
            deallocate (xyzmax)
            deallocate (auxpoint)
            deallocate (groupcenter)
         endif

         allocate (msh(dim_i)%old2new(msh(dim_i)%Nunk))
         do ii = 1, msh(dim_i)%Nunk
            msh(dim_i)%old2new(msh(dim_i)%new2old(ii)) = ii
         end do


         if (option%nogeo == 1 .and. option%knn > 0) then
            if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) "no geometrical information or distance function provided, force option%knn to be 0"
            option%knn = 0
         endif

   !>**** construct a list of k-nearest neighbours for each point
         if (option%knn > 0 .and. option%nogeo /= 3 .and. option%nogeo /= 4) then
            call FindKNNs(option, msh(dim_i), ker, stats, ptree, 1, 1)
         endif
      end do

      return

   end subroutine Cluster_partition_MD


   subroutine FindKNNs(option, msh, ker, stats, ptree, groupm_start, groupn_start)
      implicit none
      real(kind=8), allocatable :: distance(:, :)
      integer, allocatable :: order(:, :), edge_temp(:, :)

      type(Hoption)::option
      type(Hstat)::stats
      type(mesh)::msh
      type(kernelquant)::ker
      type(proctree)::ptree
      integer ii, iii, jjj, kk, jj, Bidxs, Bidxe, Navr, Maxgroup, Maxlevel, ierr
      integer num_threads
      integer, save:: my_tid = 0
      integer groupm_start, groupn_start
      real(kind=8) t1, t2, tmp

      real(kind=8), allocatable :: dist_gram(:, :)
      integer, allocatable:: rows_gram(:), cols_gram(:)
      integer(kind=8) filled, sumk
#ifdef HAVE_OPENMP
!$omp threadprivate(my_tid)
#endif

#ifdef HAVE_OPENMP
!$omp parallel default(shared)
!$omp master
      num_threads = omp_get_num_threads()
!$omp end master
      my_tid = omp_get_thread_num()
!$omp end parallel
#else
      num_threads = 1
      my_tid = 0
#endif


      tmp=0

      t1 = MPI_Wtime()
      allocate (msh%nns(msh%Nunk, option%knn))
      call LogMemory(stats, SIZEOF(msh%nns)/1024.0d3)
      msh%nns = 0
      call MPI_barrier(ptree%Comm, ierr)
      ! if(ptree%MyID==Main_ID)write(*,*)'nn0',tmp,'nns:',  SIZEOF(msh%nns)/1024.0d3, msh%Nunk*option%knn*4/1024.0d3


      allocate (distance(msh%Nunk, num_threads))
      allocate (order(msh%Nunk, num_threads))
      allocate (edge_temp(msh%Nunk, num_threads))
      distance = BPACK_Bigvalue
      ! call MPI_barrier(ptree%Comm, ierr)
      ! if(ptree%MyID==Main_ID)write(*,*)'nn0',tmp,'nns:',  SIZEOF(msh%nns)/1024.0d3, msh%Nunk*option%knn*4/1024.0d3

      Maxgroup = size(msh%basis_group, 1)
      Maxlevel = GetTreelevel(Maxgroup) - 1
      Navr = 2**Maxlevel/ptree%nproc
      Bidxs = 2**Maxlevel + ptree%MyID*Navr
      Bidxe = 2**Maxlevel + (ptree%MyID + 1)*Navr - 1
      if (ptree%MyID == ptree%nproc - 1) Bidxe = 2**(Maxlevel + 1) - 1


      ! call MPI_barrier(ptree%Comm, ierr)
      ! if(ptree%MyID==Main_ID)write(*,*)ptree%MyID,'nn1.0',tmp,'nns:',  SIZEOF(msh%nns)/1024.0d3,Bidxe-Bidxs+1,stats%Mem_Peak



      do ii = Bidxs, Bidxe
         msh%basis_group(ii)%nn = 0
      enddo
      call append_nlist(ker, option, stats, msh, ptree, groupm_start, groupn_start, 0,Bidxs, Bidxe)


      do ii = Bidxs, Bidxe
         if (msh%basis_group(ii)%nn > 0) then
            allocate (msh%basis_group(ii)%nlist(msh%basis_group(ii)%nn))
            tmp=tmp+SIZEOF(msh%basis_group(ii)%nlist)/1024.0d3
            msh%basis_group(ii)%nn = 0
         endif
      enddo
      call append_nlist(ker, option, stats, msh, ptree, groupm_start, groupn_start, 1,Bidxs, Bidxe)


      ! if(ptree%MyID==Main_ID)write(*,*)'nn2',tmp,'nns:',  SIZEOF(msh%nns)/1024.0d3,stats%Mem_Peak
      ! call MPI_barrier(ptree%Comm, ierr)

      if (option%xyzsort == 3) then
         do ii = Bidxs, Bidxe

            kk = 0
            do jj = 1, msh%basis_group(ii)%nn
               kk = kk + msh%basis_group(msh%basis_group(ii)%nlist(jj))%tail - msh%basis_group(msh%basis_group(ii)%nlist(jj))%head + 1
            enddo
            allocate (dist_gram(msh%basis_group(ii)%tail - msh%basis_group(ii)%head + 1, kk))
            allocate (rows_gram(msh%basis_group(ii)%tail - msh%basis_group(ii)%head + 1))
            allocate (cols_gram(kk))

            kk = 0
            do jj = 1, msh%basis_group(ii)%nn
               do jjj = msh%basis_group(msh%basis_group(ii)%nlist(jj))%head, msh%basis_group(msh%basis_group(ii)%nlist(jj))%tail
                  kk = kk + 1
                  cols_gram(kk) = msh%new2old(jjj)
               enddo
            enddo

            do iii = msh%basis_group(ii)%head, msh%basis_group(ii)%tail
               rows_gram(iii - msh%basis_group(ii)%head + 1) = msh%new2old(iii)
            enddo

            call distance_gram_block(msh%basis_group(ii)%tail - msh%basis_group(ii)%head + 1, kk, rows_gram, cols_gram, dist_gram, ker, msh, option, ptree, stats)
#ifdef HAVE_OPENMP
            !$omp parallel do default(shared) private(iii,kk,jj,jjj)
#endif
            do iii = msh%basis_group(ii)%head, msh%basis_group(ii)%tail
               kk = 0
               do jj = 1, msh%basis_group(ii)%nn
                  do jjj = msh%basis_group(msh%basis_group(ii)%nlist(jj))%head, msh%basis_group(msh%basis_group(ii)%nlist(jj))%tail
                     kk = kk + 1
                     distance(kk, my_tid + 1) = dist_gram(iii - msh%basis_group(ii)%head + 1, kk)
                     edge_temp(kk, my_tid + 1) = jjj
                  enddo
               enddo
               call quick_sort(distance(:, my_tid + 1), order(:, my_tid + 1), kk)
               kk = min(kk, option%knn)
               msh%nns(iii, 1:kk) = edge_temp(order(1:kk, my_tid + 1), my_tid + 1)
            enddo
#ifdef HAVE_OPENMP
            !$omp end parallel do
#endif
            deallocate (dist_gram)
            deallocate (rows_gram)
            deallocate (cols_gram)

         enddo
      else
#ifdef HAVE_OPENMP
         !$omp parallel do default(shared) private(ii,iii,kk,jj,jjj)
#endif
         do ii = Bidxs, Bidxe
            do iii = msh%basis_group(ii)%head, msh%basis_group(ii)%tail
               kk = 0
               do jj = 1, msh%basis_group(ii)%nn
                  do jjj = msh%basis_group(msh%basis_group(ii)%nlist(jj))%head, msh%basis_group(msh%basis_group(ii)%nlist(jj))%tail
                     if (iii /= jjj) then
                        kk = kk + 1
                        distance(kk, my_tid + 1) = distance_user(msh%new2old(iii), msh%new2old(jjj), ker, msh, option, ptree, stats)
                        edge_temp(kk, my_tid + 1) = jjj
                     endif
                  enddo
               enddo
               call quick_sort(distance(:, my_tid + 1), order(:, my_tid + 1), kk)
               kk = min(kk, option%knn)
               msh%nns(iii, 1:kk) = edge_temp(order(1:kk, my_tid + 1), my_tid + 1)
            enddo
         enddo
#ifdef HAVE_OPENMP
         !$omp end parallel do
#endif
      endif

      do ii=1,option%knn
         call MPI_ALLREDUCE(MPI_IN_PLACE, msh%nns(:,ii), msh%Nunk, MPI_INTEGER, MPI_MAX, ptree%Comm, ierr)
      enddo

      do ii = Bidxs, Bidxe
         if (msh%basis_group(ii)%nn > 0) deallocate(msh%basis_group(ii)%nlist)
      enddo

      deallocate (distance)
      deallocate (order)
      deallocate (edge_temp)

      t2 = MPI_Wtime()
      if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) "Finding neighbours time: ", t2 - t1
      if (c_bpack_env_trace('phase'//c_null_char) /= 0 .and. ptree%MyID == Main_ID) then
         filled = 0
         sumk = 0
         do ii = 1, option%knn
            do iii = 1, msh%Nunk
               if (msh%nns(iii, ii) /= 0) filled = filled + 1
               sumk = mod(sumk + BPACK_knn_term(iii, ii, msh%nns(iii, ii)), 2147483647_8)
            enddo
         enddo
         write (*, '(A,I0,A,I0,A,I0,A,I0,A,Es11.3,A)') '[knn] lists (legacy): N ', msh%Nunk, ', knn ', option%knn, &
            ', filled ', filled, ', checksum ', sumk, '; search ', t2 - t1, ' s'
      endif

   end subroutine FindKNNs

   !>**** One term of the checksum of k-nearest-neighbour lists (BPACK_TRACE=phase: FindKNNs and
   !> FindKNNs_distributed64 print it, so the two APIs' lists can be compared): the k-th neighbour nbr
   !> of point row, weighted by its place, modulo 2^31 - 1 (a sum of terms is independent of the order)
   integer(kind=8) function BPACK_knn_term(row, k, nbr)
      implicit none
      integer row, k, nbr
      integer(kind=8), parameter :: p = 2147483647_8
      integer(kind=8) w

      w = mod(int(row, 8)*1000003_8 + int(k, 8)*7919_8, p) + 1
      BPACK_knn_term = mod(int(nbr, 8)*w, p)
   end function BPACK_knn_term

   !>**** FindKNNs for a distributed64 matrix (msh%distributed64, nogeo 0; msh%nns stays unallocated):
   !> each rank finds the lists of its own range of the tree order only, among the candidates FindKNNs
   !> takes (the points of the leaf groups near the point's own, append_nlist with knn_near_para) and in
   !> its arithmetic (distance_geo, quick_sort), so on the same tree the lists are FindKNNs'.  The
   !> candidates' coordinates come from their ranks in one fetch (c_bpack_dist64_fetch_coordinates); the
   !> lists go to their window (c_bpack_dist64_set_knn, collective), which BPACK_knn_fetch and
   !> BPACK_knn_stage read.
   subroutine FindKNNs_distributed64(option, msh, ker, stats, ptree)
      implicit none
      type(Hoption)::option
      type(Hstat)::stats
      type(mesh)::msh
      type(kernelquant)::ker
      type(proctree)::ptree
      integer knn, Maxgroup, Maxlevel, leaf0, leaf1, Bidxs, Bidxe, nloc, own, g, ii, iii, jj, jjj, kk
      integer Dimn, d, nr, sz, maxcand, cand, pi, pj, rlast, ierr
      integer(kind=8) total, filled, sumk
      integer(kind=8), allocatable :: rfirst(:), rcount(:)
      integer, allocatable :: slot(:), nns_loc(:, :), order(:), edge_temp(:)
      logical, allocatable :: need(:)
      real(kind=8), allocatable :: xyzh(:, :), distance(:)
      real(kind=8) t1, t2, dis, vals(2), lo(2), hi(2), sm(2)

      knn = option%knn
      t1 = MPI_Wtime()
      call BPACK_require(c_associated(msh%dist64), 'FindKNNs_distributed64: the mesh has no distributed64 state')
      Maxgroup = size(msh%basis_group, 1)
      Maxlevel = GetTreelevel(Maxgroup) - 1
      leaf0 = 2**Maxlevel
      leaf1 = 2**(Maxlevel + 1) - 1
      nloc = max(0, msh%idxe - msh%idxs + 1)

      !>**** this rank's leaf groups: those of its range (the ranks' ranges are unions of groups)
      Bidxs = leaf1 + 1
      Bidxe = leaf0 - 1
      do g = leaf0, leaf1
         if (msh%basis_group(g)%tail >= msh%basis_group(g)%head .and. msh%basis_group(g)%head >= msh%idxs &
             .and. msh%basis_group(g)%tail <= msh%idxe) then
            Bidxs = min(Bidxs, g)
            Bidxe = max(Bidxe, g)
         endif
      enddo
      own = 0
      do g = Bidxs, Bidxe
         own = own + max(0, msh%basis_group(g)%tail - msh%basis_group(g)%head + 1)
      enddo
      call BPACK_require(own == nloc, 'FindKNNs_distributed64: the leaf groups do not tile this rank''s range')

      !>**** the near leaf groups of each own one, as FindKNNs lists them
      do ii = Bidxs, Bidxe
         msh%basis_group(ii)%nn = 0
      enddo
      if (Bidxs <= Bidxe) then
         call append_nlist(ker, option, stats, msh, ptree, 1, 1, 0, Bidxs, Bidxe)
         do ii = Bidxs, Bidxe
            if (msh%basis_group(ii)%nn > 0) then
               allocate (msh%basis_group(ii)%nlist(msh%basis_group(ii)%nn))
               msh%basis_group(ii)%nn = 0
            endif
         enddo
         call append_nlist(ker, option, stats, msh, ptree, 1, 1, 1, Bidxs, Bidxe)
      endif

      !>**** the candidates' coordinates: the own and near leaf groups, in runs of the tree order
      allocate (need(leaf0:leaf1), slot(leaf0:leaf1))
      need = .false.
      slot = -1
      maxcand = 0
      do ii = Bidxs, Bidxe
         need(ii) = .true.
         cand = 0
         do jj = 1, msh%basis_group(ii)%nn
            g = msh%basis_group(ii)%nlist(jj)
            need(g) = .true.
            cand = cand + max(0, msh%basis_group(g)%tail - msh%basis_group(g)%head + 1)
         enddo
         maxcand = max(maxcand, cand)
      enddo
      allocate (rfirst(leaf1 - leaf0 + 1), rcount(leaf1 - leaf0 + 1))
      nr = 0
      total = 0
      rlast = -1
      do g = leaf0, leaf1
         if (.not. need(g)) cycle
         sz = msh%basis_group(g)%tail - msh%basis_group(g)%head + 1
         if (sz <= 0) cycle
         slot(g) = int(total)
         if (nr > 0 .and. msh%basis_group(g)%head == rlast + 1) then
            rcount(nr) = rcount(nr) + sz
         else
            nr = nr + 1
            rfirst(nr) = msh%basis_group(g)%head - 1  ! (0-based)
            rcount(nr) = sz
         endif
         rlast = msh%basis_group(g)%tail
         total = total + sz
      enddo
      call BPACK_require(total < huge(1), 'FindKNNs_distributed64: too many candidate points on a rank')
      Dimn = c_bpack_dist64_point_dimension(msh%dist64)
      allocate (xyzh(max(Dimn, 1), max(total, 1_8)))
      if (nr > 0) call c_bpack_dist64_fetch_coordinates(msh%dist64, nr, rfirst, rcount, xyzh)
      deallocate (rfirst, rcount)

      !>**** the lists of the own points
      allocate (nns_loc(knn, max(nloc, 1)))
      nns_loc = 0
#ifdef HAVE_OPENMP
      !$omp parallel default(shared) private(ii, iii, jj, jjj, g, kk, pi, pj, d, dis, distance, order, edge_temp)
#endif
      allocate (distance(max(maxcand, 1)), order(max(maxcand, 1)), edge_temp(max(maxcand, 1)))
#ifdef HAVE_OPENMP
      !$omp do schedule(dynamic)
#endif
      do ii = Bidxs, Bidxe
         do iii = msh%basis_group(ii)%head, msh%basis_group(ii)%tail
            pi = slot(ii) + iii - msh%basis_group(ii)%head + 1
            kk = 0
            do jj = 1, msh%basis_group(ii)%nn
               g = msh%basis_group(ii)%nlist(jj)
               do jjj = msh%basis_group(g)%head, msh%basis_group(g)%tail
                  if (iii /= jjj) then
                     kk = kk + 1
                     pj = slot(g) + jjj - msh%basis_group(g)%head + 1
                     dis = 0d0
                     do d = 1, Dimn
                        dis = dis + (xyzh(d, pi) - xyzh(d, pj))**2
                     enddo
                     distance(kk) = dis
                     edge_temp(kk) = jjj
                  endif
               enddo
            enddo
            call quick_sort(distance, order, kk)
            kk = min(kk, knn)
            nns_loc(1:kk, iii - msh%idxs + 1) = edge_temp(order(1:kk))
         enddo
      enddo
#ifdef HAVE_OPENMP
      !$omp end do
#endif
      deallocate (distance, order, edge_temp)
#ifdef HAVE_OPENMP
      !$omp end parallel
#endif
      do ii = Bidxs, Bidxe
         if (allocated(msh%basis_group(ii)%nlist)) deallocate (msh%basis_group(ii)%nlist)
         msh%basis_group(ii)%nn = 0
      enddo
      deallocate (need, slot, xyzh)

      call c_bpack_dist64_set_knn(msh%dist64, knn, nloc, nns_loc)
      t2 = MPI_Wtime()

      vals(1) = t2 - t1
      vals(2) = dble(total - nloc)
      call MPI_ALLREDUCE(vals, lo, 2, MPI_DOUBLE_PRECISION, MPI_MIN, ptree%Comm, ierr)
      call MPI_ALLREDUCE(vals, hi, 2, MPI_DOUBLE_PRECISION, MPI_MAX, ptree%Comm, ierr)
      call MPI_ALLREDUCE(vals, sm, 2, MPI_DOUBLE_PRECISION, MPI_SUM, ptree%Comm, ierr)
      if (ptree%MyID == Main_ID .and. option%verbosity >= 0) write (*, *) "Finding neighbours time: ", hi(1)
      if (c_bpack_env_trace('phase'//c_null_char) /= 0) then
         filled = 0
         sumk = 0
         do iii = 1, nloc
            do kk = 1, knn
               if (nns_loc(kk, iii) /= 0) filled = filled + 1
               sumk = mod(sumk + BPACK_knn_term(msh%idxs + iii - 1, kk, nns_loc(kk, iii)), 2147483647_8)
            enddo
         enddo
         call MPI_ALLREDUCE(MPI_IN_PLACE, filled, 1, MPI_INTEGER8, MPI_SUM, ptree%Comm, ierr)
         call MPI_ALLREDUCE(MPI_IN_PLACE, sumk, 1, MPI_INTEGER8, MPI_SUM, ptree%Comm, ierr)
         sumk = mod(sumk, 2147483647_8)
         if (ptree%MyID == Main_ID) write (*, '(A,I0,A,I0,A,I0,A,I0,A,Es11.3,A,3Es11.3)') &
            '[knn] lists (distributed64): N ', msh%Nunk, ', knn ', knn, ', filled ', filled, ', checksum ', sumk, &
            '; search (max) ', hi(1), ' s; candidates from other ranks (min / mean / max over ranks)', &
            lo(2), sm(2)/ptree%nproc, hi(2)
      endif
      deallocate (nns_loc)
   end subroutine FindKNNs_distributed64

   !>**** The k-nearest-neighbour lists of n points given by tree index: lists(j, k) is the k-th
   !> neighbour of edges(j), 0 past the last.  A distributed64 matrix (msh%nns not allocated) fetches
   !> them from their ranks: MPI one-sided, so from serial code only (inside a parallel region,
   !> BPACK_knn_stage before it and BPACK_knn_lookup in it).
   subroutine BPACK_knn_fetch(msh, option, n, edges, lists)
      implicit none
      type(mesh)::msh
      type(Hoption)::option
      integer n, edges(*), lists(n, *)
      integer j, k

      if (n <= 0 .or. option%knn <= 0) return
      if (msh%distributed64) then
         call BPACK_require(c_associated(msh%dist64), 'BPACK_knn_fetch: the mesh has no distributed64 state')
         call c_bpack_dist64_fetch_knn(msh%dist64, n, edges, lists)
      else
         do k = 1, option%knn
            do j = 1, n
               lists(j, k) = msh%nns(edges(j), k)
            enddo
         enddo
      endif
   end subroutine BPACK_knn_fetch

   !>**** BPACK_knn_fetch of the points first .. first + count - 1
   subroutine BPACK_knn_fetch_range(msh, option, first, count, lists)
      implicit none
      type(mesh)::msh
      type(Hoption)::option
      integer first, count, lists(count, *)
      integer, allocatable :: edges(:)
      integer j

      if (count <= 0 .or. option%knn <= 0) return
      if (msh%distributed64) then
         allocate (edges(count))
         do j = 1, count
            edges(j) = first + j - 1
         enddo
         call BPACK_knn_fetch(msh, option, count, edges, lists)
         deallocate (edges)
      else
         lists(1:count, 1:option%knn) = msh%nns(first:first + count - 1, 1:option%knn)
      endif
   end subroutine BPACK_knn_fetch_range

   !>**** Before a parallel region that reads lists (BPACK_knn_lookup), in serial code: a distributed64
   !> matrix fetches the lists of the n points edges (any order, repeats allowed) into msh%knn_edges and
   !> msh%knn_rows, until BPACK_knn_release; a legacy one holds them all already
   subroutine BPACK_knn_stage(msh, option, n, edges)
      implicit none
      type(mesh)::msh
      type(Hoption)::option
      integer n, edges(*)
      integer, allocatable :: sorted(:), order(:), distinct(:), rows(:, :)
      integer j, nu

      if (.not. msh%distributed64 .or. option%knn <= 0) return
      call BPACK_require(.not. allocated(msh%knn_edges), 'BPACK_knn_stage: lists are staged already')
      call BPACK_require(c_associated(msh%dist64), 'BPACK_knn_stage: the mesh has no distributed64 state')
      nu = 0
      if (n > 0) then
         allocate (sorted(n), order(n))
         sorted = edges(1:n)
         call quick_sort_int(sorted, order, n)
         do j = 1, n
            if (nu == 0) then
               nu = 1
               sorted(1) = sorted(j)
            elseif (sorted(j) /= sorted(nu)) then
               nu = nu + 1
               sorted(nu) = sorted(j)
            endif
         enddo
      endif
      allocate (distinct(nu), rows(max(nu, 1), option%knn))
      if (nu > 0) then
         distinct = sorted(1:nu)
         call c_bpack_dist64_fetch_knn(msh%dist64, nu, distinct, rows)
      endif
      if (allocated(sorted)) deallocate (sorted, order)
      call move_alloc(distinct, msh%knn_edges)
      call move_alloc(rows, msh%knn_rows)
   end subroutine BPACK_knn_stage

   !>**** The end of BPACK_knn_stage's lists
   subroutine BPACK_knn_release(msh)
      implicit none
      type(mesh)::msh

      if (allocated(msh%knn_edges)) deallocate (msh%knn_edges)
      if (allocated(msh%knn_rows)) deallocate (msh%knn_rows)
   end subroutine BPACK_knn_release

   !>**** BPACK_knn_fetch without MPI, so inside parallel regions too: a distributed64 matrix reads the
   !> staged lists (BPACK_knn_stage), and stops the run on a point not staged
   subroutine BPACK_knn_lookup(msh, option, n, edges, lists)
      implicit none
      type(mesh)::msh
      type(Hoption)::option
      integer n, edges(*), lists(n, *)
      integer j, k, a, b, m, nu
      logical found

      if (n <= 0 .or. option%knn <= 0) return
      if (.not. msh%distributed64) then
         call BPACK_knn_fetch(msh, option, n, edges, lists)
         return
      endif
      nu = 0
      if (allocated(msh%knn_edges)) nu = size(msh%knn_edges)
      do j = 1, n
         a = 1
         b = nu
         do while (a < b)
            m = (a + b)/2
            if (msh%knn_edges(m) < edges(j)) then
               a = m + 1
            else
               b = m
            endif
         enddo
         found = .false.
         if (nu > 0) found = msh%knn_edges(a) == edges(j)
         call BPACK_require(found, 'BPACK_knn_lookup: a point whose lists were not staged (BPACK_knn_stage)')
         do k = 1, option%knn
            lists(j, k) = msh%knn_rows(a, k)
         enddo
      enddo
   end subroutine BPACK_knn_lookup

   recursive subroutine append_nlist(ker, option, stats, msh, ptree, group_m, group_n, flag,Bidxs, Bidxe)

      implicit none
      type(Hoption)::option
      type(Hstat)::stats
      type(mesh)::msh
      type(proctree)::ptree
      type(kernelquant)::ker
      integer flag, group_m, group_n
      integer ii, jj,Bidxs, Bidxe


      if (group_m*2 + 1 > size(msh%basis_group)) then
         if (group_m == group_n) then
            if(group_m>=Bidxs .and. group_m<=Bidxe)then
            msh%basis_group(group_m)%nn = msh%basis_group(group_m)%nn + 1
            if (flag == 1) then
               msh%basis_group(group_m)%nlist(msh%basis_group(group_m)%nn) = group_n
            endif
            endif
         else if (group_m < group_n) then ! only search in the upper block triangular matrix
            if(group_m>=Bidxs .and. group_m<=Bidxe)msh%basis_group(group_m)%nn = msh%basis_group(group_m)%nn + 1
            if(group_n>=Bidxs .and. group_n<=Bidxe)msh%basis_group(group_n)%nn = msh%basis_group(group_n)%nn + 1
            if (flag == 1) then
               if(group_m>=Bidxs .and. group_m<=Bidxe)msh%basis_group(group_m)%nlist(msh%basis_group(group_m)%nn) = group_n
               if(group_n>=Bidxs .and. group_n<=Bidxe)msh%basis_group(group_n)%nlist(msh%basis_group(group_n)%nn) = group_m
            endif
         endif
      else
         do ii = 1, 2
         do jj = 1, 2
            if (near_or_far_user(group_m*2 + ii - 1, group_n*2 + jj - 1, msh, option, ker, option%knn_near_para) == 0) call append_nlist(ker, option, stats, msh, ptree, group_m*2 + ii - 1, group_n*2 + jj - 1, flag,Bidxs, Bidxe)
         enddo
         enddo
      endif
   end subroutine append_nlist

   subroutine BPACK_structuring(bmat, option, msh, ker, ptree, stats)
      implicit none
      type(Hoption)::option
      type(mesh)::msh
      type(kernelquant)::ker
      type(Hstat)::stats
      type(Bmatrix)::bmat
      type(proctree)::ptree

      select case (option%format)
      case (HODLR)
         call HODLR_structuring(bmat%ho_bf, option, msh, ker, ptree, stats)
      case (HMAT,BLR)
         call Hmat_structuring(bmat%h_mat, option, msh, ker, ptree, stats)
      case (HSS)
         call HSS_structuring(bmat%hss_bf, option, msh, ker, ptree, stats)
      end select
   end subroutine BPACK_structuring



   subroutine BPACK_structuring_MD(Ndim, bmat, option, msh, ker, ptree, stats)
      implicit none
      integer Ndim
      type(Hoption)::option
      type(mesh)::msh(Ndim)
      type(kernelquant)::ker
      type(Hstat)::stats
      type(Bmatrix)::bmat
      type(proctree)::ptree

      select case (option%format)
      case (HSS_MD)
         call HSS_MD_structuring(Ndim, bmat%hss_bf_md, option, msh, ker, ptree, stats)
      case (HTENSOR)
         call HMAT_MD_structuring(Ndim, bmat%h_mat_md, option, msh, ker, ptree, stats)
      case default
         write(*,*)'not supported format in BPACK_structuring_MD:', option%format
         stop
      end select
   end subroutine BPACK_structuring_MD




   subroutine HSS_MD_structuring(Ndim, hss_bf1_md, option, msh, ker, ptree, stats)

      implicit none

      integer Ndim
      integer i, j, ii, jj, kk, iii, jjj, ll, bb, cc, gg, gg2, sortdirec, ii_sch, pgno_bplus
      integer level, edge, patch, node, group, group_touch
      integer rank, index_near, m, n, length, flag, itemp, cnt, detection, dim_i
      real T0
      real(kind=8):: tolerance, rtemp, rel_error, seperator, dist
      real(kind=8) Memory_direct_forward, Memory_butterfly_forward
      integer mm, nn, header_m, header_n, edge_m, edge_n, group_m(Ndim), group_n(Ndim), group_m1(Ndim), group_n1(Ndim), group_m2, group_n2, levelm, groupm_start(Ndim), groupm_start_global(Ndim), groupm_start1(Ndim), groupn_start1(Ndim), index_i_m, index_j_m
      integer level_c, iter, level_cc, level_BP, Nboundall, Nboundall1, Ninadmissible_max, Ninadmissible_tot, Ninadmissible_tot_loc, level_butterfly, level_butterfly_ll,groupm_ll(Ndim), level_ll, dims(Ndim),dims1(Ndim),dims2(Ndim)
      type(matrixblock_MD), pointer::blocks, block_f
      real(kind=8)::minbound, theta, phi, r, rmax, phi_tmp, measure
      real(kind=8), allocatable::Centroid_M(:, :), Centroid_N(:, :)
      integer, allocatable::Isboundary_M(:), Isboundary_N(:)
      integer Dimn, col_group, row_group, Maxgrp
      type(Hoption)::option
      type(mesh)::msh(Ndim)
      type(kernelquant)::ker
      type(Hstat)::stats
      type(hssbf_md)::hss_bf1_md
      character(len=1024)  :: strings
      type(proctree)::ptree
      integer,allocatable::boundary_map(:,:)
      type(nil_onelevel_MD),allocatable:: nlist_MD(:)
      integer pgno, bb_loc
      Maxgrp = 2**(ptree%nlevel) - 1

      hss_bf1_md%BP%level = 0
      allocate(hss_bf1_md%BP%col_group(Ndim))
      hss_bf1_md%BP%col_group = 1
      allocate(hss_bf1_md%BP%row_group(Ndim))
      hss_bf1_md%BP%row_group = 1
      hss_bf1_md%BP%pgno = 1
      allocate (hss_bf1_md%BP%LL(LplusMax))
      do ll = 1, LplusMax
         hss_bf1_md%BP%LL(ll)%Nbound = 0
         hss_bf1_md%BP%LL(ll)%Nbound_loc = 0
         hss_bf1_md%BP%LL(ll)%Nboundall = 0
      end do

      allocate(nlist_MD(LplusMax))

      hss_bf1_md%BP%LL(1)%Nbound = 1
      hss_bf1_md%BP%LL(1)%Nbound_loc = 1
      hss_bf1_md%BP%LL(1)%Nboundall = 1
      allocate (hss_bf1_md%BP%LL(1)%matrices_block(1))
      block_f => hss_bf1_md%BP%LL(1)%matrices_block(1)
      block_f%level = hss_bf1_md%BP%level
      block_f%level_butterfly = int((hss_bf1_md%Maxlevel - block_f%level)/2)*2 ! butterfly plus needs even number of levels

      allocate(block_f%col_group(Ndim))
      block_f%col_group = hss_bf1_md%BP%col_group
      allocate(block_f%row_group(Ndim))
      block_f%row_group = hss_bf1_md%BP%row_group
      block_f%pgno = hss_bf1_md%BP%pgno
      ! pgno_bplus=block_f%pgno

      block_f%Ndim = Ndim
      allocate(block_f%M(Ndim))
      allocate(block_f%N(Ndim))
      allocate(block_f%headm(Ndim))
      allocate(block_f%headn(Ndim))
      do dim_i=1,Ndim
         block_f%M(dim_i) = msh(dim_i)%basis_group(block_f%row_group(dim_i))%tail - msh(dim_i)%basis_group(block_f%row_group(dim_i))%head + 1
         block_f%N(dim_i) = msh(dim_i)%basis_group(block_f%col_group(dim_i))%tail - msh(dim_i)%basis_group(block_f%col_group(dim_i))%head + 1
         block_f%headm(dim_i) = msh(dim_i)%basis_group(block_f%row_group(dim_i))%head
         block_f%headn(dim_i) = msh(dim_i)%basis_group(block_f%col_group(dim_i))%head
      enddo

      call ComputeParallelIndices_MD(block_f, block_f%pgno, Ndim, ptree, msh)


      block_f%style = 2
      allocate (hss_bf1_md%BP%LL(1)%boundary_map(1,1,Ndim+2))
      hss_bf1_md%BP%LL(1)%boundary_map(1,1,1:Ndim) = block_f%col_group
      hss_bf1_md%BP%LL(1)%boundary_map(1,1,1+Ndim) = 1
      hss_bf1_md%BP%LL(1)%boundary_map(1,1,2+Ndim) = 1
      hss_bf1_md%BP%Lplus = 0
      groupm_ll = block_f%row_group
      level_butterfly_ll = block_f%level_butterfly
      hss_bf1_md%BP%LL(1)%level_butterfly=level_butterfly_ll
      level_ll = GetTreelevel(groupm_ll(1)) - 1

      nlist_MD(1)%len=1
      allocate(nlist_MD(1)%list(1))
      nlist_MD(1)%list(1)%nn=1
      allocate(nlist_MD(1)%list(1)%nlist(1,Ndim))
      nlist_MD(1)%list(1)%nlist(1,:)=block_f%col_group

      do ll = 1, LplusMax - 1
         if (hss_bf1_md%BP%LL(ll)%Nbound > 0) then
            hss_bf1_md%BP%Lplus = hss_bf1_md%BP%Lplus + 1
            call assert(hss_bf1_md%BP%Lplus <= LplusMax, 'increase LplusMax')

            if (ll == LplusMax - 1 .or. level_butterfly_ll == 0) then
               hss_bf1_md%BP%LL(ll + 1)%Nbound = 0
               hss_bf1_md%BP%LL(ll + 1)%Nbound_loc = 0
               hss_bf1_md%BP%LL(ll + 1)%Nboundall = 0
            else
               level_BP = hss_bf1_md%BP%level
               levelm = ceiling_safe(dble(level_butterfly_ll)/2d0)

               Nboundall = 2**(level_ll + levelm - level_BP)
               hss_bf1_md%BP%LL(ll + 1)%Nboundall=Nboundall
               groupm_start_global = hss_bf1_md%BP%row_group * Nboundall ! this is the ID of the first group at level ll+levelm
               groupm_start = hss_bf1_md%BP%row_group * 2**(level_ll - level_BP) ! this is the ID of the first group at level ll
               dims2 = Nboundall
               nlist_MD(ll+1)%len = Nboundall**Ndim
               allocate(nlist_MD(ll+1)%list(Nboundall**Ndim))
               call LogMemory(stats, SIZEOF(nlist_MD(ll+1)%list)/1024.0d3)

               do bb = 1, Nboundall**Ndim
                  nlist_MD(ll+1)%list(bb)%nn=0
               enddo

               Ninadmissible_max=0
               Ninadmissible_tot=0
               dims = 2**(level_ll)
               do gg=1,product(dims)
                  call SingleIndexToMultiIndex(Ndim,dims, gg, group_m1)
                  group_m1 = group_m1 + groupm_start -1
                  do nn=1,nlist_MD(ll)%list(gg)%nn
                     group_n1 = nlist_MD(ll)%list(gg)%nlist(nn,:)
                     Nboundall1 = 2**(levelm)
                     groupm_start1 = group_m1*2**levelm
                     groupn_start1 = group_n1*2**levelm
                     dims1 = Nboundall1
                     do bb = 1, Nboundall1**Ndim
                     do cc = 1, Nboundall1**Ndim
                        call SingleIndexToMultiIndex(Ndim,dims1, bb, group_m)
                        call SingleIndexToMultiIndex(Ndim,dims1, cc, group_n)
                        ! write(*,*)ll,group_m,groupm_start1,groupm_start_global,groupn_start1,'dd',group_n1,ll,gg,nn
                        group_m = group_m + groupm_start1 - 1
                        group_n = group_n + groupn_start1 - 1
                        if (near_or_far_user_MD(group_m, group_n, Ndim, msh, option, ker, option%near_para) == 0)then
                           group_m = group_m - groupm_start_global + 1
                           call MultiIndexToSingleIndex(Ndim,dims2, gg2, group_m)
                           nlist_MD(ll+1)%list(gg2)%nn = nlist_MD(ll+1)%list(gg2)%nn + 1
                           Ninadmissible_max = max(Ninadmissible_max,nlist_MD(ll+1)%list(gg2)%nn)
                           Ninadmissible_tot = Ninadmissible_tot +1
                        endif
                     enddo
                     enddo
                  enddo
               enddo

               do bb = 1, Nboundall**Ndim
                  allocate(nlist_MD(ll+1)%list(bb)%nlist(max(1,nlist_MD(ll+1)%list(bb)%nn),Ndim))
                  call LogMemory(stats, SIZEOF(nlist_MD(ll+1)%list(bb)%nlist)/1024.0d3)
                  nlist_MD(ll+1)%list(bb)%nn=0
               enddo

               dims = 2**(level_ll)
               do gg=1,product(dims)
                  call SingleIndexToMultiIndex(Ndim,dims, gg, group_m1)
                  group_m1 = group_m1 + groupm_start -1
                  do nn=1,nlist_MD(ll)%list(gg)%nn
                     group_n1 = nlist_MD(ll)%list(gg)%nlist(nn,:)
                     Nboundall1 = 2**(levelm)
                     groupm_start1 = group_m1*2**levelm
                     groupn_start1 = group_n1*2**levelm
                     dims1 = Nboundall1
                     do bb = 1, Nboundall1**Ndim
                     do cc = 1, Nboundall1**Ndim
                        call SingleIndexToMultiIndex(Ndim,dims1, bb, group_m)
                        call SingleIndexToMultiIndex(Ndim,dims1, cc, group_n)
                        group_m = group_m + groupm_start1 - 1
                        group_n = group_n + groupn_start1 - 1
                        if (near_or_far_user_MD(group_m, group_n, Ndim, msh, option, ker, option%near_para) == 0)then
                           group_m = group_m - groupm_start_global + 1
                           call MultiIndexToSingleIndex(Ndim,dims2, gg2, group_m)
                           nlist_MD(ll+1)%list(gg2)%nn = nlist_MD(ll+1)%list(gg2)%nn + 1
                           nlist_MD(ll+1)%list(gg2)%nlist(nlist_MD(ll+1)%list(gg2)%nn,:) = group_n
                           ! if(ll+1==2 .and. gg2==1 .and. nlist_MD(ll+1)%list(gg2)%nn==1)write(*,*)group_n,'dddd',groupn_start1,groupm_start_global
                        endif
                     enddo
                     enddo
                  enddo
               enddo

               allocate (hss_bf1_md%BP%LL(ll + 1)%boundary_map(Nboundall**Ndim,Ninadmissible_max,Ndim+2))
               hss_bf1_md%BP%LL(ll + 1)%boundary_map=-1
               call LogMemory(stats, SIZEOF(hss_bf1_md%BP%LL(ll + 1)%boundary_map)/1024.0d3)

               Ninadmissible_tot_loc=0
               Ninadmissible_tot=0
               do bb = 1, Nboundall**Ndim
                  call SingleIndexToMultiIndex(Ndim,dims2, bb, group_m)
                  group_m = group_m + groupm_start_global - 1
                  pgno = GetMshGroup_Pgno(ptree, Ndim,  group_m)
                  do nn=1,nlist_MD(ll+1)%list(bb)%nn
                     group_n = nlist_MD(ll+1)%list(bb)%nlist(nn,:)
                     hss_bf1_md%BP%LL(ll + 1)%boundary_map(bb,nn,1:Ndim)=group_n
                     Ninadmissible_tot = Ninadmissible_tot + 1
                     hss_bf1_md%BP%LL(ll + 1)%boundary_map(bb,nn,2+Ndim)=Ninadmissible_tot
                     if (IOwnPgrp(ptree, pgno)) then
                        Ninadmissible_tot_loc = Ninadmissible_tot_loc + 1
                        hss_bf1_md%BP%LL(ll + 1)%boundary_map(bb,nn,1+Ndim)=Ninadmissible_tot_loc
                     endif
                  enddo
               enddo
               hss_bf1_md%BP%LL(ll + 1)%Nbound = Ninadmissible_tot
               hss_bf1_md%BP%LL(ll + 1)%Nbound_loc = Ninadmissible_tot_loc
               call assert(Ninadmissible_tot_loc>0, 'BP%LL(ll + 1)%Nbound_loc needs to be at least 1')

               allocate (hss_bf1_md%BP%LL(ll + 1)%matrices_block(hss_bf1_md%BP%LL(ll + 1)%Nbound_loc))
               call LogMemory(stats, SIZEOF(hss_bf1_md%BP%LL(ll + 1)%matrices_block)/1024.0d3)

               do bb = 1, Nboundall**Ndim
                  call SingleIndexToMultiIndex(Ndim,dims2, bb, group_m)
                  group_m = group_m + groupm_start_global - 1
                  do jj=1,Ninadmissible_max
                     bb_loc = hss_bf1_md%BP%LL(ll + 1)%boundary_map(bb,jj,1+Ndim)
                     if (bb_loc /= -1) then
                        group_n = hss_bf1_md%BP%LL(ll + 1)%boundary_map(bb,jj,1:Ndim)
                        blocks => hss_bf1_md%BP%LL(ll + 1)%matrices_block(bb_loc)
                        blocks%Ndim = Ndim
                        allocate(blocks%row_group(Ndim))
                        allocate(blocks%col_group(Ndim))
                        blocks%row_group = group_m
                        blocks%col_group = group_n
                        blocks%level = GetTreelevel(group_m(1)) - 1
                        blocks%level_butterfly = int((hss_bf1_md%Maxlevel - blocks%level)/2)*2
                        blocks%pgno = GetMshGroup_Pgno(ptree, Ndim,  group_m)

                        allocate(blocks%M(Ndim))
                        allocate(blocks%N(Ndim))
                        allocate(blocks%headm(Ndim))
                        allocate(blocks%headn(Ndim))

                        do dim_i=1,Ndim
                           blocks%M(dim_i) = msh(dim_i)%basis_group(group_m(dim_i))%tail - msh(dim_i)%basis_group(group_m(dim_i))%head + 1
                           blocks%N(dim_i) = msh(dim_i)%basis_group(group_n(dim_i))%tail - msh(dim_i)%basis_group(group_n(dim_i))%head + 1
                           blocks%headm(dim_i) = msh(dim_i)%basis_group(group_m(dim_i))%head
                           blocks%headn(dim_i) = msh(dim_i)%basis_group(group_n(dim_i))%head
                        enddo

                        call ComputeParallelIndices_MD(blocks, blocks%pgno, Ndim, ptree, msh)
                        if (blocks%level_butterfly > 0) then
                           blocks%style = 2
                        else
                           blocks%style = 1  ! leaflevel or leaflevel+1 is dense
                           if(ptree%pgrp(blocks%pgno)%nproc>1)then
                              write(*,*)'more than one process sharing a dense block, try to reduce number of processes'
                              stop
                           endif
                        endif

                        call LogMemory(stats, SIZEOF(blocks)/1024.0d3)

                     end if
                  enddo
               end do
               groupm_ll = groupm_ll*2**levelm
               level_ll = GetTreelevel(groupm_ll(1)) - 1
               level_butterfly_ll = int((hss_bf1_md%Maxlevel - level_ll)/2)*2
               hss_bf1_md%BP%LL(ll+1)%level_butterfly=level_butterfly_ll
            end if
         else
            exit
         end if
      end do

      do ll = 1, LplusMax
      do bb = 1, nlist_MD(ll)%len
         if (allocated(nlist_MD(ll)%list(bb)%nlist)) then
            call LogMemory(stats, -SIZEOF(nlist_MD(ll)%list(bb)%nlist)/1024.0d3)
            deallocate(nlist_MD(ll)%list(bb)%nlist)
            nlist_MD(ll)%list(bb)%nn=0
         endif
      enddo
      if(nlist_MD(ll)%len>0)then
         call LogMemory(stats, -SIZEOF(nlist_MD(ll)%list)/1024.0d3)
         deallocate(nlist_MD(ll)%list)
      endif
      enddo
      deallocate(nlist_MD)

      !!!!!! hss_bf1_md%BP_inverse has not been considered yet
      ! call Bplus_copy(hss_bf1_md%BP, hss_bf1_md%BP_inverse)
      call LogMemory(stats, SIZEOF(hss_bf1_md%BP)/1024.0d3)

      do dim_i=1,Ndim
         msh(dim_i)%idxs = hss_bf1_md%BP%LL(1)%matrices_block(1)%N_p(ptree%MyID - ptree%pgrp(1)%head + 1, 1, dim_i)
         msh(dim_i)%idxe = hss_bf1_md%BP%LL(1)%matrices_block(1)%N_p(ptree%MyID - ptree%pgrp(1)%head + 1, 2, dim_i)

         ! if (allocated(msh(dim_i)%xyz)) then
         !    call LogMemory(stats, - SIZEOF(msh(dim_i)%xyz)/1024.0d3)
         !    deallocate (msh(dim_i)%xyz)
         ! endif
      enddo

   end subroutine HSS_MD_structuring




   subroutine HMAT_MD_structuring(Ndim, h_mat_md, option, msh, ker, ptree, stats)

      implicit none

      type nil_key_onelevel_MD
         integer::capacity = 0
         integer, allocatable::keys(:,:)
      end type nil_key_onelevel_MD

      integer Ndim
      integer i, j, ii, jj, kk, iii, jjj, ll, bb, cc, gg, gg2, sortdirec, ii_sch, pgno_bplus
      integer level, edge, patch, node, group, group_touch,furhter_partition, near_far, nchild
      integer rank, index_near, m, n, length, flag, itemp, cnt, detection, dim_i
      real T0
      real(kind=8):: tolerance, rtemp, rel_error, seperator, dist
      real(kind=8) Memory_direct_forward, Memory_butterfly_forward
      integer mm, nn, header_m, header_n, edge_m, edge_n, group_m(Ndim), group_n(Ndim), group_m1(Ndim), group_n1(Ndim), group_m2, group_n2, levelm, groupm_start(Ndim), groupm_start_global(Ndim), groupm_start1(Ndim), groupn_start1(Ndim), index_i_m, index_j_m
      integer level_c, iter, level_cc, level_BP, Nboundall, Nboundall1, Ninadmissible_max, Ninadmissible_tot, Ninadmissible_tot_loc, Nadmissible_max, Nadmissible_tot, Nadmissible_tot_loc, level_butterfly, level_butterfly_ll,groupm_ll(Ndim), level_ll, dims(Ndim),dims1(Ndim),dims2(Ndim)
      integer(kind=8) Ninadmissible_tot_8, Nadmissible_tot_8
      type(matrixblock_MD), pointer::blocks, block_f
      real(kind=8)::minbound, theta, phi, r, rmax, phi_tmp, measure
      real(kind=8), allocatable::Centroid_M(:, :), Centroid_N(:, :)
      integer, allocatable::Isboundary_M(:), Isboundary_N(:)
      integer Dimn, col_group, row_group, Maxgrp
      type(Hoption)::option
      type(mesh)::msh(Ndim)
      type(kernelquant)::ker
      type(Hstat)::stats
      type(Hmat_md)::h_mat_md
      character(len=1024)  :: strings
      type(proctree)::ptree
      integer,allocatable::boundary_map(:,:)
      integer, allocatable::child_offset(:,:), row_group_child(:,:), row_gg2(:), row_further(:), row_pgno(:)
      type(nil_onelevel_MD),allocatable:: nlist_MD(:)
      type(nil_onelevel_MD),allocatable:: flist_MD(:)
      type(nil_key_onelevel_MD),allocatable:: nlist_key_MD(:)
      integer pgno, bb_loc
      integer rep_capacity, trans_nrep_key, rep_slot, new_rep
      integer Nblock_data_loc, Nblock_dup_loc, dup_idx
      integer, allocatable::rep_row_key(:,:), rep_col_key(:,:), rep_style_key(:), rep_block_idx(:)
      integer cache_slot, trans_cache_size, trans_cache_capacity
      integer, allocatable::trans_cache_delta(:,:), trans_cache_nearfar(:,:,:)
      integer, allocatable::trans_cache_nnear(:,:), trans_cache_near_cc(:,:,:)
      integer, allocatable::trans_cache_nfar(:,:), trans_cache_far_cc(:,:,:)
      integer ii_pair, nadd, ierr, nlist_capacity
      integer, allocatable::child_counts(:), child_local_idx(:)
      logical row_owned, row_count_owner

      Maxgrp = 2**(ptree%nlevel) - 1

      h_mat_md%BP%level = 0
      allocate(h_mat_md%BP%col_group(Ndim))
      h_mat_md%BP%col_group = 1
      allocate(h_mat_md%BP%row_group(Ndim))
      h_mat_md%BP%row_group = 1
      h_mat_md%BP%pgno = 1
      allocate (h_mat_md%BP%LL(LplusMax))
      do ll = 1, LplusMax
         h_mat_md%BP%LL(ll)%Nbound = 0
         h_mat_md%BP%LL(ll)%Nbound_loc = 0
         h_mat_md%BP%LL(ll)%Nboundall = 0
      end do

      allocate(nlist_MD(LplusMax))
      allocate(flist_MD(LplusMax))
      allocate(nlist_key_MD(LplusMax))

      h_mat_md%BP%LL(1)%Nbound = 1
      h_mat_md%BP%LL(1)%Nbound_loc = 1
      h_mat_md%BP%LL(1)%Nboundall = 1
      allocate (h_mat_md%BP%LL(1)%matrices_block(1))
      block_f => h_mat_md%BP%LL(1)%matrices_block(1)
      block_f%level = h_mat_md%BP%level

      if (block_f%level >= option%LRlevel) then
         block_f%level_butterfly = 0 ! low rank below LRlevel
      else
         block_f%level_butterfly = min(h_mat_md%Maxlevel,option%LRlevel) - block_f%level
      endif

      allocate(block_f%col_group(Ndim))
      block_f%col_group = h_mat_md%BP%col_group
      allocate(block_f%row_group(Ndim))
      block_f%row_group = h_mat_md%BP%row_group
      block_f%pgno = h_mat_md%BP%pgno
      ! pgno_bplus=block_f%pgno

      block_f%Ndim = Ndim
      allocate(block_f%M(Ndim))
      allocate(block_f%N(Ndim))
      allocate(block_f%headm(Ndim))
      allocate(block_f%headn(Ndim))
      do dim_i=1,Ndim
         block_f%M(dim_i) = msh(dim_i)%basis_group(block_f%row_group(dim_i))%tail - msh(dim_i)%basis_group(block_f%row_group(dim_i))%head + 1
         block_f%N(dim_i) = msh(dim_i)%basis_group(block_f%col_group(dim_i))%tail - msh(dim_i)%basis_group(block_f%col_group(dim_i))%head + 1
         block_f%headm(dim_i) = msh(dim_i)%basis_group(block_f%row_group(dim_i))%head
         block_f%headn(dim_i) = msh(dim_i)%basis_group(block_f%col_group(dim_i))%head
      enddo

      call ComputeParallelIndices_MD(block_f, block_f%pgno, Ndim, ptree, msh)


      block_f%style = 4 ! The top level has no admissible blocks

      h_mat_md%BP%Lplus = 0


      groupm_ll = block_f%row_group
      level_butterfly_ll = block_f%level_butterfly
      h_mat_md%BP%LL(1)%level_butterfly=level_butterfly_ll
      level_ll = GetTreelevel(groupm_ll(1)) - 1

      nlist_MD(1)%len=1
      allocate(nlist_MD(1)%list(1))
      nlist_MD(1)%list(1)%nn=1
      allocate(nlist_MD(1)%list(1)%nlist(1,Ndim))
      nlist_MD(1)%list(1)%nlist(1,:)=block_f%col_group
      nlist_key_MD(1)%capacity=1
      allocate(nlist_key_MD(1)%keys(Ndim,1))
      nlist_key_MD(1)%keys(:,1)=block_f%row_group
      flist_MD(1)%len=0
      if(ptree%MyID==Main_ID .and. option%verbosity >= 0) then
         write(*,*)'#admissible',0,'#inadmissible',0
      endif

      do ll = 1, LplusMax - 1
         if (ll <= h_mat_md%Maxlevel+1) then
            h_mat_md%BP%Lplus = h_mat_md%BP%Lplus + 1
            call assert(h_mat_md%BP%Lplus <= LplusMax, 'increase LplusMax')

            if (ll == LplusMax - 1 .or. ll == h_mat_md%Maxlevel+1) then
               h_mat_md%BP%LL(ll + 1)%Nbound = 0
               h_mat_md%BP%LL(ll + 1)%Nbound_loc = 0
               h_mat_md%BP%LL(ll + 1)%Nboundall = 0
            else
               level_BP = h_mat_md%BP%level
               levelm = 1

               Nboundall = 2**(level_ll + levelm - level_BP)
               h_mat_md%BP%LL(ll + 1)%Nboundall=Nboundall
               groupm_start_global = h_mat_md%BP%row_group * Nboundall ! this is the ID of the first group at level ll+levelm
               groupm_start = h_mat_md%BP%row_group * 2**(level_ll - level_BP) ! this is the ID of the first group at level ll
               dims2 = Nboundall
               Nboundall1 = 2**levelm
               dims1 = Nboundall1
               nchild = Nboundall1**Ndim
               allocate(child_offset(nchild,Ndim), row_group_child(nchild,Ndim))
               allocate(row_gg2(nchild), row_further(nchild), row_pgno(nchild))
               trans_cache_size = 0
               trans_cache_capacity = 0
               rep_capacity = 64
               trans_nrep_key = 0
               allocate(rep_row_key(Ndim,rep_capacity), rep_col_key(Ndim,rep_capacity))
               allocate(rep_style_key(rep_capacity), rep_block_idx(rep_capacity))
               do bb = 1, nchild
                  call SingleIndexToMultiIndex(Ndim,dims1, bb, child_offset(bb,:))
               enddo
               if (option%trans_invariant /= 0) then
                  nlist_capacity = max(1,nlist_MD(ll)%len*nchild)
                  nlist_MD(ll+1)%len = 0
                  allocate(nlist_MD(ll+1)%list(nlist_capacity))
                  nlist_key_MD(ll+1)%capacity = nlist_capacity
                  allocate(nlist_key_MD(ll+1)%keys(Ndim,nlist_capacity))
                  call LogMemory(stats, SIZEOF(nlist_MD(ll+1)%list)/1024.0d3)
                  flist_MD(ll+1)%len = 0
               else
                  nlist_MD(ll+1)%len = Nboundall**Ndim
                  allocate(nlist_MD(ll+1)%list(Nboundall**Ndim))
                  call LogMemory(stats, SIZEOF(nlist_MD(ll+1)%list)/1024.0d3)
                  flist_MD(ll+1)%len = Nboundall**Ndim
                  allocate(flist_MD(ll+1)%list(Nboundall**Ndim))
                  call LogMemory(stats, SIZEOF(flist_MD(ll+1)%list)/1024.0d3)
               endif


               do bb = 1, nlist_MD(ll+1)%len
                  nlist_MD(ll+1)%list(bb)%nn=0
               enddo
               do bb = 1, flist_MD(ll+1)%len
                  flist_MD(ll+1)%list(bb)%nn=0
               enddo

               Ninadmissible_max=0
               Ninadmissible_tot=0
               Ninadmissible_tot_8=0
               Nadmissible_max=0
               Nadmissible_tot=0
               Nadmissible_tot_8=0
               Nadmissible_tot_loc=0
               Nblock_data_loc=0
               Nblock_dup_loc=0
               dims = 2**(level_ll)
               if (option%trans_invariant /= 0) then
                  allocate(child_counts(nchild), child_local_idx(nchild))
                  do gg=1,nlist_MD(ll)%len
                     group_m1 = nlist_key_MD(ll)%keys(:,gg)
                     groupm_start1 = group_m1*2**levelm
                     do bb = 1, nchild
                        row_group_child(bb,:) = child_offset(bb,:) + groupm_start1 - 1
                        pgno = GetMshGroup_Pgno(ptree, Ndim, row_group_child(bb,:))
                        row_pgno(bb) = pgno
                        level = GetTreelevel(row_group_child(bb,1)) - 1
                        row_further(bb) = 0
                        if (level >= option%LRlevel .and. ptree%pgrp(pgno)%nproc>1) row_further(bb) = 1
                        group_m = row_group_child(bb,:) - groupm_start_global + 1
                        call MultiIndexToSingleIndex(Ndim,dims2, row_gg2(bb), group_m)
                     enddo

                     child_counts = 0
                     child_local_idx = 0
                     do nn=1,nlist_MD(ll)%list(gg)%nn
                        group_n1 = nlist_MD(ll)%list(gg)%nlist(nn,:)
                        groupn_start1 = group_n1*2**levelm
                        call HMAT_MD_get_trans_nearfar_table(Ndim, nchild, child_offset, row_group_child, &
                           group_m1, group_n1, groupn_start1, msh, option, ker, trans_cache_delta, &
                           trans_cache_nearfar, trans_cache_nnear, trans_cache_near_cc, trans_cache_nfar, &
                           trans_cache_far_cc, trans_cache_size, trans_cache_capacity, cache_slot)
                        do bb = 1, nchild
                           group_m = row_group_child(bb,:)
                           furhter_partition = row_further(bb)
                           row_owned = IOwnPgrp(ptree, row_pgno(bb))
                           row_count_owner = (ptree%MyID == ptree%pgrp(row_pgno(bb))%head)
                           if (furhter_partition == 1) then
                              nadd = nchild
                              if (row_owned) child_counts(bb) = child_counts(bb) + nadd
                              if (row_count_owner) Ninadmissible_tot_8 = Ninadmissible_tot_8 + int(nadd,kind=8)
                           elseif (ll+1 < h_mat_md%Maxlevel+1) then
                              nadd = trans_cache_nnear(bb,cache_slot)
                              if (row_owned) child_counts(bb) = child_counts(bb) + nadd
                              if (row_count_owner) then
                                 Ninadmissible_tot_8 = Ninadmissible_tot_8 + int(nadd,kind=8)
                                 Nadmissible_tot_8 = Nadmissible_tot_8 + int(trans_cache_nfar(bb,cache_slot),kind=8)
                              endif
                              if (row_owned) then
                                 if (ptree%pgrp(row_pgno(bb))%nproc == 1) then
                                    do ii_pair = 1, trans_cache_nfar(bb,cache_slot)
                                       cc = trans_cache_far_cc(bb,ii_pair,cache_slot)
                                       group_n = child_offset(cc,:) + groupn_start1 - 1
                                       call HMAT_MD_find_trans_key(Ndim, group_m, group_n, 2, &
                                          option%trans_invariant, msh, rep_row_key, rep_col_key, rep_style_key, &
                                          rep_block_idx, trans_nrep_key, rep_capacity, rep_slot, new_rep)
                                       if (new_rep == 1) then
                                          Nblock_data_loc = Nblock_data_loc + 1
                                       else
                                          Nblock_dup_loc = Nblock_dup_loc + 1
                                       endif
                                    enddo
                                 else
                                    Nblock_data_loc = Nblock_data_loc + trans_cache_nfar(bb,cache_slot)
                                 endif
                              endif
                           else
                              if (row_count_owner) then
                                 Ninadmissible_tot_8 = Ninadmissible_tot_8 + int(trans_cache_nnear(bb,cache_slot),kind=8)
                                 Nadmissible_tot_8 = Nadmissible_tot_8 + int(trans_cache_nfar(bb,cache_slot),kind=8)
                              endif
                              if (row_owned) then
                                 if (ptree%pgrp(row_pgno(bb))%nproc == 1) then
                                    do ii_pair = 1, trans_cache_nnear(bb,cache_slot)
                                       cc = trans_cache_near_cc(bb,ii_pair,cache_slot)
                                       group_n = child_offset(cc,:) + groupn_start1 - 1
                                       call HMAT_MD_find_trans_key(Ndim, group_m, group_n, 1, &
                                          option%trans_invariant, msh, rep_row_key, rep_col_key, rep_style_key, &
                                          rep_block_idx, trans_nrep_key, rep_capacity, rep_slot, new_rep)
                                       if (new_rep == 1) then
                                          Nblock_data_loc = Nblock_data_loc + 1
                                       else
                                          Nblock_dup_loc = Nblock_dup_loc + 1
                                       endif
                                    enddo
                                    do ii_pair = 1, trans_cache_nfar(bb,cache_slot)
                                       cc = trans_cache_far_cc(bb,ii_pair,cache_slot)
                                       group_n = child_offset(cc,:) + groupn_start1 - 1
                                       call HMAT_MD_find_trans_key(Ndim, group_m, group_n, 2, &
                                          option%trans_invariant, msh, rep_row_key, rep_col_key, rep_style_key, &
                                          rep_block_idx, trans_nrep_key, rep_capacity, rep_slot, new_rep)
                                       if (new_rep == 1) then
                                          Nblock_data_loc = Nblock_data_loc + 1
                                       else
                                          Nblock_dup_loc = Nblock_dup_loc + 1
                                       endif
                                    enddo
                                 else
                                    Nblock_data_loc = Nblock_data_loc + trans_cache_nnear(bb,cache_slot) + &
                                       trans_cache_nfar(bb,cache_slot)
                                 endif
                              endif
                           endif
                        enddo
                     enddo

                     if (ll+1 < h_mat_md%Maxlevel+1) then
                        do bb = 1, nchild
                           if (child_counts(bb) <= 0) cycle
                           nlist_MD(ll+1)%len = nlist_MD(ll+1)%len + 1
                           call assert(nlist_MD(ll+1)%len <= nlist_key_MD(ll+1)%capacity, &
                              'local HTENSOR near-list capacity exceeded')
                           child_local_idx(bb) = nlist_MD(ll+1)%len
                           nlist_key_MD(ll+1)%keys(:,child_local_idx(bb)) = row_group_child(bb,:)
                           allocate(nlist_MD(ll+1)%list(child_local_idx(bb))%nlist(child_counts(bb),Ndim))
                           call LogMemory(stats, SIZEOF(nlist_MD(ll+1)%list(child_local_idx(bb))%nlist)/1024.0d3)
                           nlist_MD(ll+1)%list(child_local_idx(bb))%nn = 0
                           Ninadmissible_max = max(Ninadmissible_max, child_counts(bb))
                        enddo

                        do nn=1,nlist_MD(ll)%list(gg)%nn
                           group_n1 = nlist_MD(ll)%list(gg)%nlist(nn,:)
                           groupn_start1 = group_n1*2**levelm
                           call HMAT_MD_get_trans_nearfar_table(Ndim, nchild, child_offset, row_group_child, &
                              group_m1, group_n1, groupn_start1, msh, option, ker, trans_cache_delta, &
                              trans_cache_nearfar, trans_cache_nnear, trans_cache_near_cc, trans_cache_nfar, &
                              trans_cache_far_cc, trans_cache_size, trans_cache_capacity, cache_slot)
                           do bb = 1, nchild
                              if (child_local_idx(bb) <= 0) cycle
                              if (row_further(bb) == 1) then
                                 do cc = 1, nchild
                                    group_n = child_offset(cc,:) + groupn_start1 - 1
                                    nlist_MD(ll+1)%list(child_local_idx(bb))%nn = &
                                       nlist_MD(ll+1)%list(child_local_idx(bb))%nn + 1
                                    nlist_MD(ll+1)%list(child_local_idx(bb))%nlist( &
                                       nlist_MD(ll+1)%list(child_local_idx(bb))%nn,:) = group_n
                                 enddo
                              else
                                 do ii_pair = 1, trans_cache_nnear(bb,cache_slot)
                                    cc = trans_cache_near_cc(bb,ii_pair,cache_slot)
                                    group_n = child_offset(cc,:) + groupn_start1 - 1
                                    nlist_MD(ll+1)%list(child_local_idx(bb))%nn = &
                                       nlist_MD(ll+1)%list(child_local_idx(bb))%nn + 1
                                    nlist_MD(ll+1)%list(child_local_idx(bb))%nlist( &
                                       nlist_MD(ll+1)%list(child_local_idx(bb))%nn,:) = group_n
                                 enddo
                              endif
                           enddo
                        enddo
                     endif
                  enddo

                  call MPI_ALLREDUCE(MPI_IN_PLACE, Nadmissible_tot_8, 1, MPI_INTEGER8, MPI_SUM, &
                     ptree%pgrp(h_mat_md%BP%pgno)%Comm, ierr)
                  call MPI_ALLREDUCE(MPI_IN_PLACE, Ninadmissible_tot_8, 1, MPI_INTEGER8, MPI_SUM, &
                     ptree%pgrp(h_mat_md%BP%pgno)%Comm, ierr)

                  if(ptree%MyID==Main_ID .and. option%verbosity >= 0) then
                     write(*,*)'#admissible',Nadmissible_tot_8,'#inadmissible',Ninadmissible_tot_8
                  endif

                  h_mat_md%BP%LL(ll + 1)%Nbound = Nadmissible_tot_8
                  h_mat_md%BP%LL(ll + 1)%Nbound_loc = Nblock_data_loc
                  h_mat_md%BP%LL(ll + 1)%trans_ndup = Nblock_dup_loc
                  if (Nblock_data_loc > 0) then
                     allocate(h_mat_md%BP%LL(ll + 1)%matrices_block(Nblock_data_loc))
                     call LogMemory(stats, SIZEOF(h_mat_md%BP%LL(ll + 1)%matrices_block)/1024.0d3)
                  endif
                  if (Nblock_dup_loc > 0) then
                     allocate(h_mat_md%BP%LL(ll + 1)%trans_dup_row_group(Ndim,Nblock_dup_loc))
                     allocate(h_mat_md%BP%LL(ll + 1)%trans_dup_col_group(Ndim,Nblock_dup_loc))
                     allocate(h_mat_md%BP%LL(ll + 1)%trans_dup_rep(Nblock_dup_loc))
                     call LogMemory(stats, SIZEOF(h_mat_md%BP%LL(ll + 1)%trans_dup_row_group)/1024.0d3)
                     call LogMemory(stats, SIZEOF(h_mat_md%BP%LL(ll + 1)%trans_dup_col_group)/1024.0d3)
                     call LogMemory(stats, SIZEOF(h_mat_md%BP%LL(ll + 1)%trans_dup_rep)/1024.0d3)
                  endif
                  Nadmissible_tot_loc = 0
                  dup_idx = 0
                  trans_nrep_key = 0

                  do gg=1,nlist_MD(ll)%len
                     group_m1 = nlist_key_MD(ll)%keys(:,gg)
                     groupm_start1 = group_m1*2**levelm
                     do bb = 1, nchild
                        row_group_child(bb,:) = child_offset(bb,:) + groupm_start1 - 1
                        pgno = GetMshGroup_Pgno(ptree, Ndim, row_group_child(bb,:))
                        row_pgno(bb) = pgno
                        level = GetTreelevel(row_group_child(bb,1)) - 1
                        row_further(bb) = 0
                        if (level >= option%LRlevel .and. ptree%pgrp(pgno)%nproc>1) row_further(bb) = 1
                     enddo
                     do nn=1,nlist_MD(ll)%list(gg)%nn
                        group_n1 = nlist_MD(ll)%list(gg)%nlist(nn,:)
                        groupn_start1 = group_n1*2**levelm
                        call HMAT_MD_get_trans_nearfar_table(Ndim, nchild, child_offset, row_group_child, &
                           group_m1, group_n1, groupn_start1, msh, option, ker, trans_cache_delta, &
                           trans_cache_nearfar, trans_cache_nnear, trans_cache_near_cc, trans_cache_nfar, &
                           trans_cache_far_cc, trans_cache_size, trans_cache_capacity, cache_slot)
                        do bb = 1, nchild
                           group_m = row_group_child(bb,:)
                           row_owned = IOwnPgrp(ptree, row_pgno(bb))
                           if (.not. row_owned) cycle
                           if (row_further(bb) /= 1 .and. ll+1 < h_mat_md%Maxlevel+1) then
                              do ii_pair = 1, trans_cache_nfar(bb,cache_slot)
                                 cc = trans_cache_far_cc(bb,ii_pair,cache_slot)
                                 group_n = child_offset(cc,:) + groupn_start1 - 1
                                 near_far = 1
                                 if (ptree%pgrp(row_pgno(bb))%nproc == 1) then
                                    call HMAT_MD_find_trans_key(Ndim, group_m, group_n, 2, &
                                       option%trans_invariant, msh, rep_row_key, rep_col_key, rep_style_key, &
                                       rep_block_idx, trans_nrep_key, rep_capacity, rep_slot, new_rep)
                                 else
                                    new_rep = 1
                                    rep_slot = 0
                                 endif
                                 if (new_rep == 1) then
                                    Nadmissible_tot_loc = Nadmissible_tot_loc + 1
                                    blocks => h_mat_md%BP%LL(ll + 1)%matrices_block(Nadmissible_tot_loc)
                                    call HMAT_MD_init_block(Ndim, blocks, group_m, group_n, h_mat_md%Maxlevel, near_far, option, msh, ptree, stats)
                                    if (rep_slot > 0) rep_block_idx(rep_slot) = Nadmissible_tot_loc
                                 else
                                    dup_idx = dup_idx + 1
                                    h_mat_md%BP%LL(ll + 1)%trans_dup_row_group(:,dup_idx) = group_m
                                    h_mat_md%BP%LL(ll + 1)%trans_dup_col_group(:,dup_idx) = group_n
                                    h_mat_md%BP%LL(ll + 1)%trans_dup_rep(dup_idx) = rep_block_idx(rep_slot)
                                 endif
                              enddo
                           elseif (ll+1 >= h_mat_md%Maxlevel+1) then
                              do ii_pair = 1, trans_cache_nnear(bb,cache_slot)
                                 cc = trans_cache_near_cc(bb,ii_pair,cache_slot)
                                 group_n = child_offset(cc,:) + groupn_start1 - 1
                                 near_far = 0
                                 if (ptree%pgrp(row_pgno(bb))%nproc == 1) then
                                    call HMAT_MD_find_trans_key(Ndim, group_m, group_n, 1, &
                                       option%trans_invariant, msh, rep_row_key, rep_col_key, rep_style_key, &
                                       rep_block_idx, trans_nrep_key, rep_capacity, rep_slot, new_rep)
                                 else
                                    new_rep = 1
                                    rep_slot = 0
                                 endif
                                 if (new_rep == 1) then
                                    Nadmissible_tot_loc = Nadmissible_tot_loc + 1
                                    blocks => h_mat_md%BP%LL(ll + 1)%matrices_block(Nadmissible_tot_loc)
                                    call HMAT_MD_init_block(Ndim, blocks, group_m, group_n, h_mat_md%Maxlevel, near_far, option, msh, ptree, stats)
                                    if (rep_slot > 0) rep_block_idx(rep_slot) = Nadmissible_tot_loc
                                 else
                                    dup_idx = dup_idx + 1
                                    h_mat_md%BP%LL(ll + 1)%trans_dup_row_group(:,dup_idx) = group_m
                                    h_mat_md%BP%LL(ll + 1)%trans_dup_col_group(:,dup_idx) = group_n
                                    h_mat_md%BP%LL(ll + 1)%trans_dup_rep(dup_idx) = rep_block_idx(rep_slot)
                                 endif
                              enddo
                              do ii_pair = 1, trans_cache_nfar(bb,cache_slot)
                                 cc = trans_cache_far_cc(bb,ii_pair,cache_slot)
                                 group_n = child_offset(cc,:) + groupn_start1 - 1
                                 near_far = 1
                                 if (ptree%pgrp(row_pgno(bb))%nproc == 1) then
                                    call HMAT_MD_find_trans_key(Ndim, group_m, group_n, 2, &
                                       option%trans_invariant, msh, rep_row_key, rep_col_key, rep_style_key, &
                                       rep_block_idx, trans_nrep_key, rep_capacity, rep_slot, new_rep)
                                 else
                                    new_rep = 1
                                    rep_slot = 0
                                 endif
                                 if (new_rep == 1) then
                                    Nadmissible_tot_loc = Nadmissible_tot_loc + 1
                                    blocks => h_mat_md%BP%LL(ll + 1)%matrices_block(Nadmissible_tot_loc)
                                    call HMAT_MD_init_block(Ndim, blocks, group_m, group_n, h_mat_md%Maxlevel, near_far, option, msh, ptree, stats)
                                    if (rep_slot > 0) rep_block_idx(rep_slot) = Nadmissible_tot_loc
                                 else
                                    dup_idx = dup_idx + 1
                                    h_mat_md%BP%LL(ll + 1)%trans_dup_row_group(:,dup_idx) = group_m
                                    h_mat_md%BP%LL(ll + 1)%trans_dup_col_group(:,dup_idx) = group_n
                                    h_mat_md%BP%LL(ll + 1)%trans_dup_rep(dup_idx) = rep_block_idx(rep_slot)
                                 endif
                              enddo
                           endif
                        enddo
                     enddo
                  enddo

                  call assert(Nadmissible_tot_loc == h_mat_md%BP%LL(ll + 1)%Nbound_loc, &
                     'local HTENSOR block count changed between structuring passes')
                  call assert(dup_idx == h_mat_md%BP%LL(ll + 1)%trans_ndup, &
                     'compact HTENSOR duplicate count changed between structuring passes')
                  call HMAT_MD_group_trans_duplicates(h_mat_md%BP%LL(ll + 1), stats)
                  deallocate(child_counts, child_local_idx)
               else
                  do gg=1,product(dims)
                     call SingleIndexToMultiIndex(Ndim,dims, gg, group_m1)
                     group_m1 = group_m1 + groupm_start -1
                     groupm_start1 = group_m1*2**levelm
                     do bb = 1, nchild
                        row_group_child(bb,:) = child_offset(bb,:) + groupm_start1 - 1
                        pgno = GetMshGroup_Pgno(ptree, Ndim, row_group_child(bb,:))
                        row_pgno(bb) = pgno
                        level = GetTreelevel(row_group_child(bb,1)) - 1
                        row_further(bb) = 0
                        if (level >= option%LRlevel .and. ptree%pgrp(pgno)%nproc>1) row_further(bb) = 1
                        group_m = row_group_child(bb,:) - groupm_start_global + 1
                        call MultiIndexToSingleIndex(Ndim,dims2, row_gg2(bb), group_m)
                     enddo
                     do nn=1,nlist_MD(ll)%list(gg)%nn
                        group_n1 = nlist_MD(ll)%list(gg)%nlist(nn,:)
                        groupn_start1 = group_n1*2**levelm
                        do bb = 1, nchild
                        do cc = 1, nchild
                           group_m = row_group_child(bb,:)
                           group_n = child_offset(cc,:) + groupn_start1 - 1
                           furhter_partition = row_further(bb)
                           gg2 = row_gg2(bb)
                           near_far = near_or_far_user_MD(group_m, group_n, Ndim, msh, option, ker, option%near_para)

                           if (near_far == 0 .and. ll+1 < h_mat_md%Maxlevel+1 .or. furhter_partition==1)then
                              nlist_MD(ll+1)%list(gg2)%nn = nlist_MD(ll+1)%list(gg2)%nn + 1
                              Ninadmissible_max = max(Ninadmissible_max,nlist_MD(ll+1)%list(gg2)%nn)
                              Ninadmissible_tot = Ninadmissible_tot +1
                              Ninadmissible_tot_8 = Ninadmissible_tot_8 + 1_8
                           else
                              flist_MD(ll+1)%list(gg2)%nn = flist_MD(ll+1)%list(gg2)%nn + 1
                              Nadmissible_max = max(Nadmissible_max,flist_MD(ll+1)%list(gg2)%nn)
                              if(near_far == 0)then
                                 Ninadmissible_tot = Ninadmissible_tot +1
                                 Ninadmissible_tot_8 = Ninadmissible_tot_8 + 1_8
                              else
                                 Nadmissible_tot = Nadmissible_tot +1
                                 Nadmissible_tot_8 = Nadmissible_tot_8 + 1_8
                              endif
                           endif
                        enddo
                        enddo
                     enddo
                  enddo
                  if(ptree%MyID==Main_ID .and. option%verbosity >= 0) then
                     write(*,*)'#admissible',Nadmissible_tot_8,'#inadmissible',Ninadmissible_tot_8
                  endif

                  do bb = 1, Nboundall**Ndim
                     if (nlist_MD(ll+1)%list(bb)%nn > 0) then
                        allocate(nlist_MD(ll+1)%list(bb)%nlist(nlist_MD(ll+1)%list(bb)%nn,Ndim))
                        call LogMemory(stats, SIZEOF(nlist_MD(ll+1)%list(bb)%nlist)/1024.0d3)
                     endif
                     nlist_MD(ll+1)%list(bb)%nn=0
                     if (flist_MD(ll+1)%list(bb)%nn > 0) then
                        allocate(flist_MD(ll+1)%list(bb)%nlist(flist_MD(ll+1)%list(bb)%nn,Ndim))
                        call LogMemory(stats, SIZEOF(flist_MD(ll+1)%list(bb)%nlist)/1024.0d3)
                     endif
                     flist_MD(ll+1)%list(bb)%nn=0
                  enddo

                  do gg=1,product(dims)
                     call SingleIndexToMultiIndex(Ndim,dims, gg, group_m1)
                     group_m1 = group_m1 + groupm_start -1
                     groupm_start1 = group_m1*2**levelm
                     do bb = 1, nchild
                        row_group_child(bb,:) = child_offset(bb,:) + groupm_start1 - 1
                        pgno = GetMshGroup_Pgno(ptree, Ndim, row_group_child(bb,:))
                        row_pgno(bb) = pgno
                        level = GetTreelevel(row_group_child(bb,1)) - 1
                        row_further(bb) = 0
                        if (level >= option%LRlevel .and. ptree%pgrp(pgno)%nproc>1) row_further(bb) = 1
                        group_m = row_group_child(bb,:) - groupm_start_global + 1
                        call MultiIndexToSingleIndex(Ndim,dims2, row_gg2(bb), group_m)
                     enddo
                     do nn=1,nlist_MD(ll)%list(gg)%nn
                        group_n1 = nlist_MD(ll)%list(gg)%nlist(nn,:)
                        groupn_start1 = group_n1*2**levelm
                        do bb = 1, nchild
                        do cc = 1, nchild
                           group_m = row_group_child(bb,:)
                           group_n = child_offset(cc,:) + groupn_start1 - 1
                           furhter_partition = row_further(bb)
                           gg2 = row_gg2(bb)
                           near_far = near_or_far_user_MD(group_m, group_n, Ndim, msh, option, ker, option%near_para)

                           if (near_far == 0 .and. ll+1 < h_mat_md%Maxlevel+1 .or. furhter_partition==1)then
                              nlist_MD(ll+1)%list(gg2)%nn = nlist_MD(ll+1)%list(gg2)%nn + 1
                              nlist_MD(ll+1)%list(gg2)%nlist(nlist_MD(ll+1)%list(gg2)%nn,:) = group_n
                              ! if(ll+1==2 .and. gg2==1 .and. nlist_MD(ll+1)%list(gg2)%nn==1)write(*,*)group_n,'dddd',groupn_start1,groupm_start_global
                           else
                              flist_MD(ll+1)%list(gg2)%nn = flist_MD(ll+1)%list(gg2)%nn + 1
                              flist_MD(ll+1)%list(gg2)%nlist(flist_MD(ll+1)%list(gg2)%nn,:) = group_n
                           endif
                        enddo
                        enddo
                     enddo
                  enddo

                  allocate (h_mat_md%BP%LL(ll + 1)%boundary_map(Nboundall**Ndim,Nadmissible_max,Ndim+2))
                  h_mat_md%BP%LL(ll + 1)%boundary_map=-1
                  call LogMemory(stats, SIZEOF(h_mat_md%BP%LL(ll + 1)%boundary_map)/1024.0d3)

                  Nadmissible_tot_loc=0
                  Nadmissible_tot=0
                  do bb = 1, Nboundall**Ndim
                     call SingleIndexToMultiIndex(Ndim,dims2, bb, group_m)
                     group_m = group_m + groupm_start_global - 1
                     pgno = GetMshGroup_Pgno(ptree, Ndim,  group_m)
                     do nn=1,flist_MD(ll+1)%list(bb)%nn
                        group_n = flist_MD(ll+1)%list(bb)%nlist(nn,:)
                        h_mat_md%BP%LL(ll + 1)%boundary_map(bb,nn,1:Ndim)=group_n
                        Nadmissible_tot = Nadmissible_tot + 1
                        h_mat_md%BP%LL(ll + 1)%boundary_map(bb,nn,2+Ndim)=Nadmissible_tot
                        if (IOwnPgrp(ptree, pgno)) then
                           Nadmissible_tot_loc = Nadmissible_tot_loc + 1
                           h_mat_md%BP%LL(ll + 1)%boundary_map(bb,nn,1+Ndim)=Nadmissible_tot_loc
                        endif
                     enddo
                  enddo
                  h_mat_md%BP%LL(ll + 1)%Nbound = Nadmissible_tot
                  h_mat_md%BP%LL(ll + 1)%Nbound_loc = Nadmissible_tot_loc
                  if(Nadmissible_tot_loc>0)then
                     allocate (h_mat_md%BP%LL(ll + 1)%matrices_block(h_mat_md%BP%LL(ll + 1)%Nbound_loc))
                     call LogMemory(stats, SIZEOF(h_mat_md%BP%LL(ll + 1)%matrices_block)/1024.0d3)
                  endif

                  do bb = 1, Nboundall**Ndim
                     call SingleIndexToMultiIndex(Ndim,dims2, bb, group_m)
                     group_m = group_m + groupm_start_global - 1
                     do jj=1,Nadmissible_max
                        bb_loc = h_mat_md%BP%LL(ll + 1)%boundary_map(bb,jj,1+Ndim)
                        if (bb_loc /= -1) then
                           group_n = h_mat_md%BP%LL(ll + 1)%boundary_map(bb,jj,1:Ndim)
                           blocks => h_mat_md%BP%LL(ll + 1)%matrices_block(bb_loc)
                           near_far = near_or_far_user_MD(group_m, group_n, Ndim, msh, option, ker, option%near_para)
                           call HMAT_MD_init_block(Ndim, blocks, group_m, group_n, h_mat_md%Maxlevel, near_far, option, msh, ptree, stats)
                        end if
                     enddo
                  end do
               endif
               groupm_ll = groupm_ll*2**levelm
               level_ll = GetTreelevel(groupm_ll(1)) - 1
               if (level_ll >= option%LRlevel) then
                  level_butterfly_ll = 0
               else
                  level_butterfly_ll = h_mat_md%Maxlevel - level_ll
               endif
               h_mat_md%BP%LL(ll+1)%level_butterfly=level_butterfly_ll
               deallocate(child_offset, row_group_child, row_gg2, row_further, row_pgno)
               deallocate(rep_row_key, rep_col_key, rep_style_key, rep_block_idx)
               if (allocated(trans_cache_delta)) deallocate(trans_cache_delta)
               if (allocated(trans_cache_nearfar)) deallocate(trans_cache_nearfar)
               if (allocated(trans_cache_nnear)) deallocate(trans_cache_nnear)
               if (allocated(trans_cache_near_cc)) deallocate(trans_cache_near_cc)
               if (allocated(trans_cache_nfar)) deallocate(trans_cache_nfar)
               if (allocated(trans_cache_far_cc)) deallocate(trans_cache_far_cc)
            end if
            call HMAT_MD_clear_nil_level(nlist_MD(ll), stats)
            call HMAT_MD_clear_nil_level(flist_MD(ll), stats)
            if (allocated(nlist_key_MD(ll)%keys)) deallocate(nlist_key_MD(ll)%keys)
         else
            exit
         end if
      end do

      do ll = 1, LplusMax
         if (allocated(nlist_key_MD(ll)%keys)) deallocate(nlist_key_MD(ll)%keys)
      enddo
      deallocate(nlist_key_MD)

      do ll = 1, LplusMax
      do bb = 1, nlist_MD(ll)%len
         if (allocated(nlist_MD(ll)%list(bb)%nlist)) then
            call LogMemory(stats, -SIZEOF(nlist_MD(ll)%list(bb)%nlist)/1024.0d3)
            deallocate(nlist_MD(ll)%list(bb)%nlist)
            nlist_MD(ll)%list(bb)%nn=0
         endif
      enddo
      if(nlist_MD(ll)%len>0)then
         call LogMemory(stats, -SIZEOF(nlist_MD(ll)%list)/1024.0d3)
         deallocate(nlist_MD(ll)%list)
      endif
      enddo
      deallocate(nlist_MD)

      do ll = 1, LplusMax
      do bb = 1, flist_MD(ll)%len
         if (allocated(flist_MD(ll)%list(bb)%nlist)) then
            call LogMemory(stats, -SIZEOF(flist_MD(ll)%list(bb)%nlist)/1024.0d3)
            deallocate(flist_MD(ll)%list(bb)%nlist)
            flist_MD(ll)%list(bb)%nn=0
         endif
      enddo
      if(flist_MD(ll)%len>0)then
         call LogMemory(stats, -SIZEOF(flist_MD(ll)%list)/1024.0d3)
         deallocate(flist_MD(ll)%list)
      endif
      enddo
      deallocate(flist_MD)



      !!!!!! h_mat_md%BP_inverse has not been considered yet
      ! call Bplus_copy(h_mat_md%BP, h_mat_md%BP_inverse)
      call LogMemory(stats, SIZEOF(h_mat_md%BP)/1024.0d3)

      do dim_i=1,Ndim
         msh(dim_i)%idxs = h_mat_md%BP%LL(1)%matrices_block(1)%N_p(ptree%MyID - ptree%pgrp(1)%head + 1, 1, dim_i)
         msh(dim_i)%idxe = h_mat_md%BP%LL(1)%matrices_block(1)%N_p(ptree%MyID - ptree%pgrp(1)%head + 1, 2, dim_i)

         ! if (allocated(msh(dim_i)%xyz)) then
         !    call LogMemory(stats, - SIZEOF(msh(dim_i)%xyz)/1024.0d3)
         !    deallocate (msh(dim_i)%xyz)
         ! endif
      enddo

   end subroutine HMAT_MD_structuring


   subroutine HMAT_MD_clear_nil_level(onelevel, stats)

      implicit none
      type(nil_onelevel_MD)::onelevel
      type(Hstat)::stats
      integer bb

      if (.not. allocated(onelevel%list)) then
         onelevel%len = 0
         return
      endif
      do bb = 1, onelevel%len
         if (allocated(onelevel%list(bb)%nlist)) then
            call LogMemory(stats, -SIZEOF(onelevel%list(bb)%nlist)/1024.0d3)
            deallocate(onelevel%list(bb)%nlist)
            onelevel%list(bb)%nn = 0
         endif
      enddo
      call LogMemory(stats, -SIZEOF(onelevel%list)/1024.0d3)
      deallocate(onelevel%list)
      onelevel%len = 0

   end subroutine HMAT_MD_clear_nil_level


   subroutine HMAT_MD_init_block(Ndim, block, group_m, group_n, Maxlevel, near_far, option, msh, ptree, stats)

      implicit none
      integer Ndim, Maxlevel, near_far, dim_i
      integer group_m(Ndim), group_n(Ndim)
      type(matrixblock_MD)::block
      type(Hoption)::option
      type(mesh)::msh(Ndim)
      type(proctree)::ptree
      type(Hstat)::stats

      block%Ndim = Ndim
      allocate(block%row_group(Ndim))
      allocate(block%col_group(Ndim))
      block%row_group = group_m
      block%col_group = group_n
      block%level = GetTreelevel(group_m(1)) - 1
      if (block%level >= option%LRlevel) then
         block%level_butterfly = 0
      else
         block%level_butterfly = min(Maxlevel,option%LRlevel) - block%level
      endif
      block%pgno = GetMshGroup_Pgno(ptree, Ndim, group_m)

      allocate(block%M(Ndim))
      allocate(block%N(Ndim))
      allocate(block%headm(Ndim))
      allocate(block%headn(Ndim))
      do dim_i = 1, Ndim
         block%M(dim_i) = msh(dim_i)%basis_group(group_m(dim_i))%tail - &
            msh(dim_i)%basis_group(group_m(dim_i))%head + 1
         block%N(dim_i) = msh(dim_i)%basis_group(group_n(dim_i))%tail - &
            msh(dim_i)%basis_group(group_n(dim_i))%head + 1
         block%headm(dim_i) = msh(dim_i)%basis_group(group_m(dim_i))%head
         block%headn(dim_i) = msh(dim_i)%basis_group(group_n(dim_i))%head
      enddo

      call ComputeParallelIndices_MD(block, block%pgno, Ndim, ptree, msh)
      if (near_far == 1) then
         block%style = 2
      else
         block%style = 1
         if (ptree%pgrp(block%pgno)%nproc > 1) then
            write(*,*)'more than one process sharing a dense block, try to reduce number of processes'
            stop
         endif
      endif
      call LogMemory(stats, SIZEOF(block)/1024.0d3)

   end subroutine HMAT_MD_init_block


   subroutine HMAT_MD_get_trans_nearfar_table(Ndim, nchild, child_offset, row_group_child, &
      group_m1, group_n1, groupn_start1, msh, option, ker, trans_cache_delta, &
      trans_cache_nearfar, trans_cache_nnear, trans_cache_near_cc, trans_cache_nfar, &
      trans_cache_far_cc, trans_cache_size, trans_cache_capacity, cache_slot)

      implicit none

      integer Ndim, nchild
      integer child_offset(nchild,Ndim), row_group_child(nchild,Ndim)
      integer group_m1(Ndim), group_n1(Ndim), groupn_start1(Ndim)
      type(mesh)::msh(Ndim)
      type(Hoption)::option
      type(kernelquant)::ker
      integer, allocatable, intent(inout)::trans_cache_delta(:,:), trans_cache_nearfar(:,:,:)
      integer, allocatable, intent(inout)::trans_cache_nnear(:,:), trans_cache_near_cc(:,:,:)
      integer, allocatable, intent(inout)::trans_cache_nfar(:,:), trans_cache_far_cc(:,:,:)
      integer, intent(inout)::trans_cache_size, trans_cache_capacity
      integer, intent(out)::cache_slot
      integer bb, cc, ii, new_capacity
      integer group_delta(Ndim), group_m(Ndim), group_n(Ndim), near_far
      integer, allocatable::delta_tmp(:,:), nearfar_tmp(:,:,:)
      integer, allocatable::nnear_tmp(:,:), near_cc_tmp(:,:,:), nfar_tmp(:,:), far_cc_tmp(:,:,:)

      group_delta = group_m1 - group_n1
      cache_slot = 0
      do ii = 1, trans_cache_size
         if (all(trans_cache_delta(:,ii) == group_delta)) then
            cache_slot = ii
            exit
         endif
      enddo

      if (cache_slot == 0) then
         if (trans_cache_capacity == 0) then
            trans_cache_capacity = 128
            allocate(trans_cache_delta(Ndim,trans_cache_capacity))
            allocate(trans_cache_nearfar(nchild,nchild,trans_cache_capacity))
            allocate(trans_cache_nnear(nchild,trans_cache_capacity))
            allocate(trans_cache_near_cc(nchild,nchild,trans_cache_capacity))
            allocate(trans_cache_nfar(nchild,trans_cache_capacity))
            allocate(trans_cache_far_cc(nchild,nchild,trans_cache_capacity))
         elseif (trans_cache_size == trans_cache_capacity) then
            new_capacity = trans_cache_capacity*2
            allocate(delta_tmp(Ndim,new_capacity))
            allocate(nearfar_tmp(nchild,nchild,new_capacity))
            allocate(nnear_tmp(nchild,new_capacity))
            allocate(near_cc_tmp(nchild,nchild,new_capacity))
            allocate(nfar_tmp(nchild,new_capacity))
            allocate(far_cc_tmp(nchild,nchild,new_capacity))
            delta_tmp(:,1:trans_cache_capacity) = trans_cache_delta
            nearfar_tmp(:,:,1:trans_cache_capacity) = trans_cache_nearfar
            nnear_tmp(:,1:trans_cache_capacity) = trans_cache_nnear
            near_cc_tmp(:,:,1:trans_cache_capacity) = trans_cache_near_cc
            nfar_tmp(:,1:trans_cache_capacity) = trans_cache_nfar
            far_cc_tmp(:,:,1:trans_cache_capacity) = trans_cache_far_cc
            call move_alloc(delta_tmp, trans_cache_delta)
            call move_alloc(nearfar_tmp, trans_cache_nearfar)
            call move_alloc(nnear_tmp, trans_cache_nnear)
            call move_alloc(near_cc_tmp, trans_cache_near_cc)
            call move_alloc(nfar_tmp, trans_cache_nfar)
            call move_alloc(far_cc_tmp, trans_cache_far_cc)
            trans_cache_capacity = new_capacity
         endif

         trans_cache_size = trans_cache_size + 1
         cache_slot = trans_cache_size
         trans_cache_delta(:,cache_slot) = group_delta
         trans_cache_nnear(:,cache_slot) = 0
         trans_cache_nfar(:,cache_slot) = 0
         do bb = 1, nchild
         do cc = 1, nchild
            group_m = row_group_child(bb,:)
            group_n = child_offset(cc,:) + groupn_start1 - 1
            near_far = near_or_far_user_MD(group_m, group_n, Ndim, msh, option, ker, option%near_para)
            trans_cache_nearfar(bb,cc,cache_slot) = near_far
            if (near_far == 0) then
               trans_cache_nnear(bb,cache_slot) = trans_cache_nnear(bb,cache_slot) + 1
               trans_cache_near_cc(bb,trans_cache_nnear(bb,cache_slot),cache_slot) = cc
            else
               trans_cache_nfar(bb,cache_slot) = trans_cache_nfar(bb,cache_slot) + 1
               trans_cache_far_cc(bb,trans_cache_nfar(bb,cache_slot),cache_slot) = cc
            endif
         enddo
         enddo
      endif

   end subroutine HMAT_MD_get_trans_nearfar_table


   subroutine HMAT_MD_find_trans_key(Ndim, group_m, group_n, style, trans_invariant, msh, &
      rep_row, rep_col, rep_style, rep_block, nrep, capacity, rep_slot, new_rep)

      implicit none
      integer Ndim, style, trans_invariant, nrep, capacity, rep_slot, new_rep
      integer group_m(Ndim), group_n(Ndim)
      integer, allocatable, intent(inout)::rep_row(:,:), rep_col(:,:), rep_style(:), rep_block(:)
      type(mesh)::msh(Ndim)
      integer rr, dim_i, dim_j, delta_i, delta_j, used(Ndim)
      integer(kind=8) dist_group, dist_rep
      integer, allocatable::row_tmp(:,:), col_tmp(:,:), style_tmp(:), block_tmp(:)
      logical compatible, found

      rep_slot = 0
      new_rep = 0
      dist_group = sum(int(group_m - group_n,kind=8)**2)
      do rr = 1, nrep
         if (rep_style(rr) /= style) cycle
         if (trans_invariant == 1) then
            if (.not. all(rep_row(:,rr) - rep_col(:,rr) == group_m - group_n)) cycle
            compatible = .true.
            do dim_i = 1, Ndim
               if (msh(dim_i)%basis_group(rep_row(dim_i,rr))%tail - &
                   msh(dim_i)%basis_group(rep_row(dim_i,rr))%head /= &
                   msh(dim_i)%basis_group(group_m(dim_i))%tail - &
                   msh(dim_i)%basis_group(group_m(dim_i))%head) compatible = .false.
               if (msh(dim_i)%basis_group(rep_col(dim_i,rr))%tail - &
                   msh(dim_i)%basis_group(rep_col(dim_i,rr))%head /= &
                   msh(dim_i)%basis_group(group_n(dim_i))%tail - &
                   msh(dim_i)%basis_group(group_n(dim_i))%head) compatible = .false.
            enddo
            if (.not. compatible) cycle
         elseif (trans_invariant == 2) then
            dist_rep = sum(int(rep_row(:,rr) - rep_col(:,rr),kind=8)**2)
            if (dist_rep /= dist_group) cycle
            used = 0
            compatible = .true.
            do dim_i = 1, Ndim
               delta_i = group_m(dim_i) - group_n(dim_i)
               found = .false.
               do dim_j = 1, Ndim
                  if (used(dim_j) == 1) cycle
                  delta_j = rep_row(dim_j,rr) - rep_col(dim_j,rr)
                  if (abs(delta_i) /= abs(delta_j)) cycle
                  if (msh(dim_i)%basis_group(group_m(dim_i))%tail - &
                      msh(dim_i)%basis_group(group_m(dim_i))%head /= &
                      msh(dim_j)%basis_group(rep_row(dim_j,rr))%tail - &
                      msh(dim_j)%basis_group(rep_row(dim_j,rr))%head) cycle
                  if (msh(dim_i)%basis_group(group_n(dim_i))%tail - &
                      msh(dim_i)%basis_group(group_n(dim_i))%head /= &
                      msh(dim_j)%basis_group(rep_col(dim_j,rr))%tail - &
                      msh(dim_j)%basis_group(rep_col(dim_j,rr))%head) cycle
                  used(dim_j) = 1
                  found = .true.
                  exit
               enddo
               if (.not. found) compatible = .false.
            enddo
            if (.not. compatible) cycle
         else
            cycle
         endif
         rep_slot = rr
         return
      enddo

      if (nrep == capacity) then
         allocate(row_tmp(Ndim,2*capacity), col_tmp(Ndim,2*capacity), style_tmp(2*capacity), block_tmp(2*capacity))
         row_tmp(:,1:capacity) = rep_row
         col_tmp(:,1:capacity) = rep_col
         style_tmp(1:capacity) = rep_style
         block_tmp(1:capacity) = rep_block
         call move_alloc(row_tmp, rep_row)
         call move_alloc(col_tmp, rep_col)
         call move_alloc(style_tmp, rep_style)
         call move_alloc(block_tmp, rep_block)
         capacity = 2*capacity
      endif
      nrep = nrep + 1
      rep_row(:,nrep) = group_m
      rep_col(:,nrep) = group_n
      rep_style(nrep) = style
      rep_slot = nrep
      new_rep = 1

   end subroutine HMAT_MD_find_trans_key


   subroutine HMAT_MD_group_trans_duplicates(level, stats)

      implicit none
      type(onelplus_MD)::level
      type(Hstat)::stats
      integer, allocatable::counts(:), next_member(:)
      integer bb, rep_bb, cursor

      if (level%trans_ndup <= 0) return
      allocate(counts(level%Nbound_loc), next_member(level%Nbound_loc))
      counts = 0
      do bb = 1, level%trans_ndup
         rep_bb = level%trans_dup_rep(bb)
         call assert(rep_bb > 0 .and. rep_bb <= level%Nbound_loc, 'invalid compact HTENSOR representative')
         counts(rep_bb) = counts(rep_bb) + 1
      enddo

      allocate(level%trans_dup_member_offset(level%Nbound_loc + 1))
      allocate(level%trans_dup_member_list(level%trans_ndup))
      level%trans_dup_member_offset(1) = 1
      do rep_bb = 1, level%Nbound_loc
         level%trans_dup_member_offset(rep_bb + 1) = level%trans_dup_member_offset(rep_bb) + counts(rep_bb)
      enddo
      next_member = level%trans_dup_member_offset(1:level%Nbound_loc)
      do bb = 1, level%trans_ndup
         rep_bb = level%trans_dup_rep(bb)
         cursor = next_member(rep_bb)
         level%trans_dup_member_list(cursor) = bb
         next_member(rep_bb) = cursor + 1
      enddo
      call LogMemory(stats, SIZEOF(level%trans_dup_member_offset)/1024.0d3)
      call LogMemory(stats, SIZEOF(level%trans_dup_member_list)/1024.0d3)
      call LogMemory(stats, -SIZEOF(level%trans_dup_rep)/1024.0d3)
      deallocate(level%trans_dup_rep)
      deallocate(counts, next_member)

   end subroutine HMAT_MD_group_trans_duplicates





   subroutine HSS_structuring(hss_bf1, option, msh, ker, ptree, stats)

      implicit none

      integer i, j, ii, jj, kk, iii, jjj, ll, bb, cc, gg, sortdirec, ii_sch, pgno_bplus
      integer level, edge, patch, node, group, group_touch
      integer rank, index_near, m, n, length, flag, itemp, cnt, detection
      real T0
      real(kind=8):: tolerance, rtemp, rel_error, seperator, dist
      real(kind=8) Memory_direct_forward, Memory_butterfly_forward
      integer mm, nn, header_m, header_n, edge_m, edge_n, group_m, group_m_tmp(1),group_n, group_m1, group_n1, group_m2, group_n2, levelm, groupm_start, groupm_start1, groupn_start1, index_i_m, index_j_m
      integer level_c, iter, level_cc, level_BP, Nboundall, Nboundall1, Ninadmissible_max, Ninadmissible_tot, level_butterfly, level_butterfly_ll,groupm_ll, level_ll
      type(matrixblock), pointer::blocks, block_f, block_sch, block_inv
      real(kind=8)::minbound, theta, phi, r, rmax, phi_tmp, measure
      real(kind=8), allocatable::Centroid_M(:, :), Centroid_N(:, :)
      integer, allocatable::Isboundary_M(:), Isboundary_N(:)
      integer Dimn, col_group, row_group, Maxgrp
      type(Hoption)::option
      type(mesh)::msh
      type(kernelquant)::ker
      type(Hstat)::stats
      type(hssbf)::hss_bf1
      character(len=1024)  :: strings
      type(proctree)::ptree
      integer,allocatable::boundary_map(:,:)
      logical:: keep_local
      integer:: Ninadmissible_tot_loc, bb_loc, pgno

      ! When the HSS-BF is only used as a fast matvec (no factorization), each process only keeps the blocks it owns (as HSS_MD_structuring does).
      ! The factorization still needs all blocks on every process.
      keep_local = (option%precon == NOPRECON)

      Maxgrp = 2**(ptree%nlevel) - 1

      hss_bf1%N = msh%Nunk
      hss_bf1%BP%level = 0
      hss_bf1%BP%col_group = 1
      hss_bf1%BP%row_group = 1
      hss_bf1%BP%pgno = 1

      allocate (hss_bf1%BP%LL(LplusMax))
      do ll = 1, LplusMax
         hss_bf1%BP%LL(ll)%Nbound = 0
      end do

      hss_bf1%BP%LL(1)%Nbound = 1
      allocate (hss_bf1%BP%LL(1)%matrices_block(1))
      block_f => hss_bf1%BP%LL(1)%matrices_block(1)
      block_f%level = hss_bf1%BP%level
      block_f%level_butterfly = int((hss_bf1%Maxlevel - block_f%level)/2)*2 ! butterfly plus needs even number of levels

      block_f%col_group = hss_bf1%BP%col_group
      block_f%row_group = hss_bf1%BP%row_group
      block_f%pgno = hss_bf1%BP%pgno
      ! pgno_bplus=block_f%pgno

      block_f%M = msh%basis_group(block_f%row_group)%tail - msh%basis_group(block_f%row_group)%head + 1
      block_f%N = msh%basis_group(block_f%col_group)%tail - msh%basis_group(block_f%col_group)%head + 1
      block_f%headm = msh%basis_group(block_f%row_group)%head
      block_f%headn = msh%basis_group(block_f%col_group)%head

      call ComputeParallelIndices(block_f, block_f%pgno, ptree, msh)

      block_f%style = 2
      allocate (hss_bf1%BP%LL(1)%boundary_map(1,1))
      hss_bf1%BP%LL(1)%boundary_map(1,1) = block_f%col_group
      if (keep_local) then
         hss_bf1%BP%LL(1)%Nbound_loc = 1
         hss_bf1%BP%LL(1)%groupm_start = block_f%row_group
         allocate (hss_bf1%BP%LL(1)%blk_loc(1,1))
         hss_bf1%BP%LL(1)%blk_loc(1,1) = 1
         hss_bf1%BP%leaf_level = hss_bf1%Maxlevel
         allocate (hss_bf1%BP%leaf_head(2**hss_bf1%Maxlevel + 1))
         do gg = 1, 2**hss_bf1%Maxlevel
            hss_bf1%BP%leaf_head(gg) = msh%basis_group(2**hss_bf1%Maxlevel + gg - 1)%head
         enddo
         hss_bf1%BP%leaf_head(2**hss_bf1%Maxlevel + 1) = msh%basis_group(1)%tail + 1
         call LogMemory(stats, SIZEOF(hss_bf1%BP%leaf_head)/1024.0d3)
      endif
      hss_bf1%BP%Lplus = 0
      groupm_ll = block_f%row_group
      level_butterfly_ll = block_f%level_butterfly
      level_ll = GetTreelevel(groupm_ll) - 1
      msh%basis_group(groupm_ll)%nn = 1
      allocate(msh%basis_group(groupm_ll)%nlist(1))
      msh%basis_group(groupm_ll)%nlist(1) = block_f%col_group

      do ll = 1, LplusMax - 1
         if (hss_bf1%BP%LL(ll)%Nbound > 0) then
            hss_bf1%BP%Lplus = hss_bf1%BP%Lplus + 1
            call assert(hss_bf1%BP%Lplus <= LplusMax, 'increase LplusMax')

            if (ll == LplusMax - 1 .or. level_butterfly_ll == 0) then
               hss_bf1%BP%LL(ll + 1)%Nbound = 0
            else
               level_BP = hss_bf1%BP%level
               levelm = ceiling_safe(dble(level_butterfly_ll)/2d0)


               groupm_start = groupm_ll*2**levelm
               Nboundall = 2**(level_ll + levelm - level_BP)
               do bb = 1, Nboundall
                  group_m = bb + groupm_start - 1
                  msh%basis_group(group_m)%nn=0
               enddo

               Ninadmissible_max=0
               Ninadmissible_tot=0
               do gg=groupm_ll,groupm_ll+2**(level_ll) -1
                  group_m1 = gg
                  do nn=1,msh%basis_group(gg)%nn
                     group_n1 = msh%basis_group(gg)%nlist(nn)
                     Nboundall1 = 2**(levelm)
                     groupm_start1 = group_m1*2**levelm
                     groupn_start1 = group_n1*2**levelm
                     do bb = 1, Nboundall1
                     do cc = 1, Nboundall1
                        group_m = bb + groupm_start1 - 1
                        group_n = cc + groupn_start1 - 1
                        if (near_or_far_user(group_m, group_n, msh, option, ker, option%near_para) == 0)then
                           msh%basis_group(group_m)%nn = msh%basis_group(group_m)%nn + 1
                           Ninadmissible_max = max(Ninadmissible_max,msh%basis_group(group_m)%nn)
                           Ninadmissible_tot = Ninadmissible_tot +1
                        endif
                     enddo
                     enddo
                  enddo
               enddo

               do bb = 1, Nboundall
                  group_m = bb + groupm_start - 1
                  allocate(msh%basis_group(group_m)%nlist(max(1,msh%basis_group(group_m)%nn)))
                  msh%basis_group(group_m)%nn=0
               enddo

               do gg=groupm_ll,groupm_ll+2**(level_ll) -1
                  group_m1 = gg
                  do nn=1,msh%basis_group(gg)%nn
                     group_n1 = msh%basis_group(gg)%nlist(nn)
                     Nboundall1 = 2**(levelm)
                     groupm_start1 = group_m1*2**levelm
                     groupn_start1 = group_n1*2**levelm
                     do bb = 1, Nboundall1
                     do cc = 1, Nboundall1
                        group_m = bb + groupm_start1 - 1
                        group_n = cc + groupn_start1 - 1
                        if (near_or_far_user(group_m, group_n, msh, option, ker, option%near_para) == 0)then
                           msh%basis_group(group_m)%nn = msh%basis_group(group_m)%nn + 1
                           msh%basis_group(group_m)%nlist(msh%basis_group(group_m)%nn)=group_n
                        endif
                     enddo
                     enddo
                  enddo
               enddo

               allocate (hss_bf1%BP%LL(ll + 1)%boundary_map(Nboundall,Ninadmissible_max))
               call LogMemory(stats, SIZEOF(hss_bf1%BP%LL(ll + 1)%boundary_map)/1024.0d3)
               hss_bf1%BP%LL(ll + 1)%boundary_map=-1
               do bb = 1, Nboundall
                  group_m = bb + groupm_start - 1
                  do nn=1,msh%basis_group(group_m)%nn
                     group_n = msh%basis_group(group_m)%nlist(nn)
                     hss_bf1%BP%LL(ll + 1)%boundary_map(bb,nn)=group_n
                  enddo
               enddo
               hss_bf1%BP%LL(ll + 1)%Nbound = Ninadmissible_tot

               ! local index of the blocks owned by this process (all blocks if keep_local is false)
               Ninadmissible_tot_loc = 0
               if (keep_local) then
                  allocate (hss_bf1%BP%LL(ll + 1)%blk_loc(Nboundall,Ninadmissible_max))
                  call LogMemory(stats, SIZEOF(hss_bf1%BP%LL(ll + 1)%blk_loc)/1024.0d3)
                  hss_bf1%BP%LL(ll + 1)%blk_loc = -1
                  hss_bf1%BP%LL(ll + 1)%groupm_start = groupm_start
                  do bb = 1, Nboundall
                     group_m_tmp(1) = bb + groupm_start - 1
                     pgno = GetMshGroup_Pgno(ptree, 1,  group_m_tmp)
                     if (IOwnPgrp(ptree, pgno)) then
                        do jj=1,Ninadmissible_max
                           if (hss_bf1%BP%LL(ll + 1)%boundary_map(bb,jj) /= -1) then
                              Ninadmissible_tot_loc = Ninadmissible_tot_loc + 1
                              hss_bf1%BP%LL(ll + 1)%blk_loc(bb,jj) = Ninadmissible_tot_loc
                           endif
                        enddo
                     endif
                  enddo
                  hss_bf1%BP%LL(ll + 1)%Nbound_loc = Ninadmissible_tot_loc
                  call assert(Ninadmissible_tot_loc > 0, 'HSS_structuring: each process should own at least one block per layer')
                  allocate (hss_bf1%BP%LL(ll + 1)%matrices_block(Ninadmissible_tot_loc))
               else
                  allocate (hss_bf1%BP%LL(ll + 1)%matrices_block(hss_bf1%BP%LL(ll + 1)%Nbound))
               endif
               call LogMemory(stats, SIZEOF(hss_bf1%BP%LL(ll + 1)%matrices_block)/1024.0d3)
               cnt = 0
               do bb = 1, Nboundall
                  do jj=1,Ninadmissible_max
                     if (hss_bf1%BP%LL(ll + 1)%boundary_map(bb,jj) /= -1) then
                        if (keep_local) then
                           bb_loc = hss_bf1%BP%LL(ll + 1)%blk_loc(bb,jj)
                           if (bb_loc == -1) cycle
                        else
                           cnt = cnt + 1
                           bb_loc = cnt
                        endif
                        group_m = bb + groupm_start - 1
                        group_n = hss_bf1%BP%LL(ll + 1)%boundary_map(bb,jj)
                        blocks => hss_bf1%BP%LL(ll + 1)%matrices_block(bb_loc)
                        blocks%row_group = group_m
                        blocks%col_group = group_n
                        blocks%level = GetTreelevel(group_m) - 1
                        blocks%level_butterfly = int((hss_bf1%Maxlevel - blocks%level)/2)*2
                        group_m_tmp(1) = group_m
                        blocks%pgno = GetMshGroup_Pgno(ptree, 1,  group_m_tmp)

                        blocks%M = msh%basis_group(group_m)%tail - msh%basis_group(group_m)%head + 1
                        blocks%N = msh%basis_group(group_n)%tail - msh%basis_group(group_n)%head + 1
                        blocks%headm = msh%basis_group(group_m)%head
                        blocks%headn = msh%basis_group(group_n)%head

                        call ComputeParallelIndices(blocks, blocks%pgno, ptree, msh)
                        if (blocks%level_butterfly > 0) then
                           blocks%style = 2
                        else
                           blocks%style = 1  ! leaflevel or leaflevel+1 is dense
                           if(ptree%pgrp(blocks%pgno)%nproc>1)then
                              write(*,*)'more than one process sharing a dense block, try to reduce number of processes'
                              stop
                           endif
                        endif
                     end if
                  enddo
               end do
               groupm_ll = groupm_ll*2**levelm
               level_ll = GetTreelevel(groupm_ll) - 1
               level_butterfly_ll = int((hss_bf1%Maxlevel - level_ll)/2)*2
            end if
         else
            exit
         end if
      end do

      do gg=1,msh%Maxgroup
         if (allocated(msh%basis_group(gg)%nlist)) then
            deallocate(msh%basis_group(gg)%nlist)
            msh%basis_group(gg)%nn=0
         endif
      enddo



      if (.not. keep_local) call Bplus_copy(hss_bf1%BP, hss_bf1%BP_inverse) ! HSS_factorization makes this copy again; without a factorization it is not needed
      call LogMemory(stats, SIZEOF(hss_bf1%BP)/1024.0d3 + SIZEOF(hss_bf1%BP_inverse)/1024.0d3)


      msh%idxs = hss_bf1%BP%LL(1)%matrices_block(1)%N_p(ptree%MyID - ptree%pgrp(1)%head + 1, 1)
      msh%idxe = hss_bf1%BP%LL(1)%matrices_block(1)%N_p(ptree%MyID - ptree%pgrp(1)%head + 1, 2)

      if (allocated(msh%xyz)) then
         call LogMemory(stats, - SIZEOF(msh%xyz)/1024.0d3)
         ! deallocate (msh%xyz)
      endif

   end subroutine HSS_structuring

   subroutine HODLR_structuring(ho_bf1, option, msh, ker, ptree, stats)

      implicit none

      integer i, j, ii, jj, kk, iii, jjj, ll, bb, sortdirec, ii_sch, pgno_bplus
      integer level, edge, patch, node, group, group_touch
      integer rank, index_near, m, n, length, flag, itemp, cnt, detection
      real T0
      real(kind=8):: tolerance, rtemp, rel_error, seperator, dist
      real(kind=8) Memory_direct_forward, Memory_butterfly_forward
      integer mm, nn, header_m, header_n, edge_m, edge_n, group_m, group_tmp(1),group_tmp_1(1), group_n, group_m1, group_n1, group_m2, group_n2, levelm, groupm_start, index_i_m, index_j_m
      integer level_c, iter, level_cc, level_BP, Nboundall, level_butterfly
      type(matrixblock), pointer::blocks, block_f, block_sch, block_inv
      real(kind=8)::minbound, theta, phi, r, rmax, phi_tmp, measure
      real(kind=8), allocatable::Centroid_M(:, :), Centroid_N(:, :)
      integer, allocatable::Isboundary_M(:), Isboundary_N(:)
      integer Dimn, col_group, row_group, Maxgrp
      type(Hoption)::option
      type(mesh)::msh
      type(kernelquant)::ker
      type(Hstat)::stats
      type(hobf)::ho_bf1
      character(len=1024)  :: strings
      type(proctree)::ptree

      Maxgrp = 2**(ptree%nlevel) - 1

      if (option%sym > 0) then
         call assert(option%format == HODLR, 'option%sym>0 requires option%format=HODLR')
         call assert(option%LRlevel == 0, 'option%sym>0 requires option%LRlevel=0')
         call assert(option%use_zfp /= 1, 'option%sym>0 does not support ZFP-compressed dense leaves')
      endif
      call HODLR_gpu_check_options(option, ptree)

      ho_bf1%N = msh%Nunk
      allocate (ho_bf1%levels(ho_bf1%Maxlevel + 1))
      call LogMemory(stats, SIZEOF(ho_bf1%levels)/1024.0d3)


      do level_c = 1, ho_bf1%Maxlevel + 1
         ho_bf1%levels(level_c)%level = level_c
         if (level_c == ho_bf1%Maxlevel + 1) then
            ho_bf1%levels(level_c)%N_block_forward = 2**(level_c - 1)
         else
            ho_bf1%levels(level_c)%N_block_forward = 2**level_c
         endif
         ho_bf1%levels(level_c)%N_block_inverse = 2**(level_c - 1)
         ho_bf1%levels(level_c)%Bidxs = 2**(ho_bf1%Maxlevel + 1)
         ho_bf1%levels(level_c)%Bidxe = -2**(ho_bf1%Maxlevel + 1)

         allocate (ho_bf1%levels(level_c)%BP(ho_bf1%levels(level_c)%N_block_forward))
         call LogMemory(stats, SIZEOF(ho_bf1%levels(level_c)%BP)/1024.0d3)
         allocate (ho_bf1%levels(level_c)%BP_inverse(ho_bf1%levels(level_c)%N_block_inverse))
         call LogMemory(stats, SIZEOF(ho_bf1%levels(level_c)%BP_inverse)/1024.0d3)
         allocate (ho_bf1%levels(level_c)%BP_inverse_update(ho_bf1%levels(level_c)%N_block_forward))
         call LogMemory(stats, SIZEOF(ho_bf1%levels(level_c)%BP_inverse_update)/1024.0d3)
         allocate (ho_bf1%levels(level_c)%BP_inverse_schur(ho_bf1%levels(level_c)%N_block_inverse))
         call LogMemory(stats, SIZEOF(ho_bf1%levels(level_c)%BP_inverse_schur)/1024.0d3)
         allocate (ho_bf1%levels(level_c)%SymFactor(ho_bf1%levels(level_c)%N_block_inverse))
         call LogMemory(stats, SIZEOF(ho_bf1%levels(level_c)%SymFactor)/1024.0d3)
      end do

      ho_bf1%levels(1)%BP_inverse(1)%level = 0
      ho_bf1%levels(1)%BP_inverse(1)%col_group = 1
      ho_bf1%levels(1)%BP_inverse(1)%row_group = 1
      ho_bf1%levels(1)%BP_inverse(1)%pgno = 1
      ! ho_bf1%levels(1)%BP_inverse(1)%style = 2

      ! treat hodlr as a full matrix if Maxlevel=0
      if (ho_bf1%Maxlevel == 0) then
         ho_bf1%levels(1)%BP(1)%level = 0
         ho_bf1%levels(1)%BP(1)%col_group = 1
         ho_bf1%levels(1)%BP(1)%row_group = 1
         ho_bf1%levels(1)%BP(1)%pgno = 1
      endif

      do level_c = 1, ho_bf1%Maxlevel
         do ii = 1, ho_bf1%levels(level_c)%N_block_inverse
            col_group = ho_bf1%levels(level_c)%BP_inverse(ii)%col_group
            row_group = ho_bf1%levels(level_c)%BP_inverse(ii)%row_group

            allocate (ho_bf1%levels(level_c)%BP_inverse(ii)%LL(LplusMax))
            do ll = 1, LplusMax
               ho_bf1%levels(level_c)%BP_inverse(ii)%LL(ll)%Nbound = 0
            end do
            ho_bf1%levels(level_c)%BP_inverse(ii)%LL(1)%Nbound = 1

            allocate (ho_bf1%levels(level_c)%BP_inverse(ii)%LL(1)%matrices_block(1))
            block_inv => ho_bf1%levels(level_c)%BP_inverse(ii)%LL(1)%matrices_block(1)
            block_inv%col_group = col_group
            block_inv%row_group = row_group
            block_inv%level = ho_bf1%levels(level_c)%BP_inverse(ii)%level
            block_inv%pgno = ho_bf1%levels(level_c)%BP_inverse(ii)%pgno
            block_inv%headm = msh%basis_group(row_group)%head
            block_inv%headn = msh%basis_group(col_group)%head
            block_inv%M = msh%basis_group(row_group)%tail - msh%basis_group(row_group)%head + 1
            block_inv%N = msh%basis_group(col_group)%tail - msh%basis_group(col_group)%head + 1

            block_inv%level_butterfly = min(ho_bf1%Maxlevel,option%LRlevel) - block_inv%level

            call ComputeParallelIndices(block_inv, block_inv%pgno, ptree, msh)

            if (IOwnPgrp(ptree, block_inv%pgno)) then
               ho_bf1%levels(level_c)%Bidxs = min(ho_bf1%levels(level_c)%Bidxs, ii)
               ho_bf1%levels(level_c)%Bidxe = max(ho_bf1%levels(level_c)%Bidxe, ii)
            endif

            if (GetTreelevel(ho_bf1%levels(level_c)%BP_inverse(ii)%pgno) == ptree%nlevel) then
               ho_bf1%levels(level_c)%BP(ii*2 - 1)%pgno = ho_bf1%levels(level_c)%BP_inverse(ii)%pgno
               ho_bf1%levels(level_c)%BP(ii*2)%pgno = ho_bf1%levels(level_c)%BP_inverse(ii)%pgno
               ho_bf1%levels(level_c + 1)%BP_inverse(ii*2 - 1)%pgno = ho_bf1%levels(level_c)%BP_inverse(ii)%pgno
               ho_bf1%levels(level_c + 1)%BP_inverse(ii*2)%pgno = ho_bf1%levels(level_c)%BP_inverse(ii)%pgno
               ho_bf1%levels(level_c)%BP_inverse_schur(ii)%pgno = ho_bf1%levels(level_c)%BP_inverse(ii)%pgno
            else
               ho_bf1%levels(level_c)%BP(ii*2 - 1)%pgno = ho_bf1%levels(level_c)%BP_inverse(ii)%pgno*2
               ho_bf1%levels(level_c)%BP(ii*2)%pgno = ho_bf1%levels(level_c)%BP_inverse(ii)%pgno*2 + 1
               ho_bf1%levels(level_c + 1)%BP_inverse(ii*2 - 1)%pgno = ho_bf1%levels(level_c)%BP_inverse(ii)%pgno*2
               ho_bf1%levels(level_c + 1)%BP_inverse(ii*2)%pgno = ho_bf1%levels(level_c)%BP_inverse(ii)%pgno*2 + 1
               ho_bf1%levels(level_c)%BP_inverse_schur(ii)%pgno = ho_bf1%levels(level_c)%BP_inverse(ii)%pgno
            endif

            ! off-diagonal blocks and their updates
            ho_bf1%levels(level_c)%BP(ii*2 - 1)%level = level_c
            ho_bf1%levels(level_c)%BP(ii*2 - 1)%col_group = col_group*2 + 1
            ho_bf1%levels(level_c)%BP(ii*2 - 1)%row_group = row_group*2
            ho_bf1%levels(level_c)%BP(ii*2)%level = level_c
            ho_bf1%levels(level_c)%BP(ii*2)%col_group = col_group*2
            ho_bf1%levels(level_c)%BP(ii*2)%row_group = row_group*2 + 1

            ! schur complement of every two off-diagonal blocks
            ho_bf1%levels(level_c)%BP_inverse_schur(ii)%level = level_c + 1
            ho_bf1%levels(level_c)%BP_inverse_schur(ii)%col_group = col_group*2
            ho_bf1%levels(level_c)%BP_inverse_schur(ii)%row_group = row_group*2
            ho_bf1%levels(level_c)%BP_inverse_schur(ii)%Lplus = 1

            ! diagonal blocks and their inverses at bottom level
            if (level_c == ho_bf1%Maxlevel) then
               ho_bf1%levels(level_c + 1)%BP(ii*2 - 1)%level = level_c + 1
               ho_bf1%levels(level_c + 1)%BP(ii*2 - 1)%col_group = col_group*2
               ho_bf1%levels(level_c + 1)%BP(ii*2 - 1)%row_group = row_group*2
               ho_bf1%levels(level_c + 1)%BP(ii*2)%level = level_c + 1
               ho_bf1%levels(level_c + 1)%BP(ii*2)%col_group = col_group*2 + 1
               ho_bf1%levels(level_c + 1)%BP(ii*2)%row_group = row_group*2 + 1
               if (GetTreelevel(ho_bf1%levels(level_c)%BP_inverse(ii)%pgno) == ptree%nlevel) then
                  ho_bf1%levels(level_c + 1)%BP(ii*2 - 1)%pgno = ho_bf1%levels(level_c)%BP_inverse(ii)%pgno
                  ho_bf1%levels(level_c + 1)%BP(ii*2)%pgno = ho_bf1%levels(level_c)%BP_inverse(ii)%pgno
               else
                  ho_bf1%levels(level_c + 1)%BP(ii*2 - 1)%pgno = ho_bf1%levels(level_c)%BP_inverse(ii)%pgno*2
                  ho_bf1%levels(level_c + 1)%BP(ii*2)%pgno = ho_bf1%levels(level_c)%BP_inverse(ii)%pgno*2 + 1
               endif
            end if

            ho_bf1%levels(level_c + 1)%BP_inverse(ii*2 - 1)%level = level_c
            ho_bf1%levels(level_c + 1)%BP_inverse(ii*2 - 1)%col_group = col_group*2
            ho_bf1%levels(level_c + 1)%BP_inverse(ii*2 - 1)%row_group = row_group*2
            ho_bf1%levels(level_c + 1)%BP_inverse(ii*2)%level = level_c
            ho_bf1%levels(level_c + 1)%BP_inverse(ii*2)%col_group = col_group*2 + 1
            ho_bf1%levels(level_c + 1)%BP_inverse(ii*2)%row_group = row_group*2 + 1
         end do
      end do

      ! do level_c = 1,ho_bf1%Maxlevel+1
      ! deallocate(ho_bf1%levels(level_c)%BP_inverse)
      ! enddo

      Dimn = 0
      if (allocated(msh%xyz)) Dimn = size(msh%xyz, 1)

      do level_c = 1, ho_bf1%Maxlevel + 1
         do ii = 1, ho_bf1%levels(level_c)%N_block_forward
            ! if(IOwnPgrp(ptree,ho_bf1%levels(level_c)%BP(ii)%pgno))then
            if (level_c == ho_bf1%Maxlevel + 1) then

               ! bottom level dense blocks
               ho_bf1%levels(level_c)%BP(ii)%Lplus = 1
               allocate (ho_bf1%levels(level_c)%BP(ii)%LL(LplusMax))
               do ll = 1, LplusMax
                  ho_bf1%levels(level_c)%BP(ii)%LL(ll)%Nbound = 0
               end do
               ho_bf1%levels(level_c)%BP(ii)%LL(1)%Nbound = 1
               allocate (ho_bf1%levels(level_c)%BP(ii)%LL(1)%matrices_block(1))
               block_f => ho_bf1%levels(level_c)%BP(ii)%LL(1)%matrices_block(1)
               block_f%level = ho_bf1%levels(level_c)%BP(ii)%level
               block_f%col_group = ho_bf1%levels(level_c)%BP(ii)%col_group
               block_f%row_group = ho_bf1%levels(level_c)%BP(ii)%row_group
               block_f%style = 1  !!!!! be careful here
               group_tmp(1) = block_f%row_group
               block_f%pgno = GetMshGroup_Pgno(ptree, 1, group_tmp)

               block_f%M = msh%basis_group(block_f%row_group)%tail - msh%basis_group(block_f%row_group)%head + 1
               block_f%N = msh%basis_group(block_f%col_group)%tail - msh%basis_group(block_f%col_group)%head + 1
               block_f%headm = msh%basis_group(block_f%row_group)%head
               block_f%headn = msh%basis_group(block_f%col_group)%head
               block_f%level_butterfly = 0
               ! call ComputeParallelIndices(block_f,block_f%pgno,ptree,msh)  ! block_f%level= Maxlevel+1 causes a bug in ComputeParallelIndices
               block_f%M_loc = block_f%M
               block_f%N_loc = block_f%N
               allocate (block_f%M_p(1, 2))
               block_f%M_p(1, 1) = 1
               block_f%M_p(1, 2) = block_f%M
               allocate (block_f%N_p(1, 2))
               block_f%N_p(1, 1) = 1
               block_f%N_p(1, 2) = block_f%N

               ! bottom level dense blocks' inverse
               ho_bf1%levels(level_c)%BP_inverse(ii)%Lplus = 1
               allocate (ho_bf1%levels(level_c)%BP_inverse(ii)%LL(LplusMax))
               do ll = 1, LplusMax
                  ho_bf1%levels(level_c)%BP_inverse(ii)%LL(ll)%Nbound = 0
               end do
               ho_bf1%levels(level_c)%BP_inverse(ii)%LL(1)%Nbound = 1
               allocate (ho_bf1%levels(level_c)%BP_inverse(ii)%LL(1)%matrices_block(1))
               block_inv => ho_bf1%levels(level_c)%BP_inverse(ii)%LL(1)%matrices_block(1)
               block_inv%level = ho_bf1%levels(level_c)%BP_inverse(ii)%level
               block_inv%col_group = ho_bf1%levels(level_c)%BP_inverse(ii)%col_group
               block_inv%row_group = ho_bf1%levels(level_c)%BP_inverse(ii)%row_group
               block_inv%style = 1  !!!!! be careful here
               group_tmp(1) = block_inv%row_group
               block_inv%pgno = GetMshGroup_Pgno(ptree, 1, group_tmp)


               block_inv%M = msh%basis_group(block_inv%row_group)%tail - msh%basis_group(block_inv%row_group)%head + 1
               block_inv%N = msh%basis_group(block_inv%col_group)%tail - msh%basis_group(block_inv%col_group)%head + 1
               block_inv%headm = msh%basis_group(block_inv%row_group)%head
               block_inv%headn = msh%basis_group(block_inv%col_group)%head
               block_inv%level_butterfly = 0
               call ComputeParallelIndices(block_inv, block_inv%pgno, ptree, msh)
               if (IOwnPgrp(ptree, block_inv%pgno)) then
                  ho_bf1%levels(level_c)%Bidxs = min(ho_bf1%levels(level_c)%Bidxs, ii)
                  ho_bf1%levels(level_c)%Bidxe = max(ho_bf1%levels(level_c)%Bidxe, ii)
               endif
            else
               allocate (ho_bf1%levels(level_c)%BP(ii)%LL(LplusMax))
               do ll = 1, LplusMax
                  ho_bf1%levels(level_c)%BP(ii)%LL(ll)%Nbound = 0
               end do

               ho_bf1%levels(level_c)%BP(ii)%LL(1)%Nbound = 1
               allocate (ho_bf1%levels(level_c)%BP(ii)%LL(1)%matrices_block(1))
               block_f => ho_bf1%levels(level_c)%BP(ii)%LL(1)%matrices_block(1)
               block_f%level = ho_bf1%levels(level_c)%BP(ii)%level

               if (level_c > option%LRlevel) then
                  block_f%level_butterfly = 0 ! low rank below LRlevel
               else
                  if (ho_bf1%Maxlevel - block_f%level < option%lnoBP) then
                     block_f%level_butterfly = min(ho_bf1%Maxlevel,option%LRlevel) - ho_bf1%levels(level_c)%BP(ii)%level   ! butterfly
                  else
                     block_f%level_butterfly = int((min(ho_bf1%Maxlevel,option%LRlevel) - ho_bf1%levels(level_c)%BP(ii)%level)/2)*2 ! butterfly plus needs even number of levels
                  endif
               endif

               block_f%col_group = ho_bf1%levels(level_c)%BP(ii)%col_group
               block_f%row_group = ho_bf1%levels(level_c)%BP(ii)%row_group
               group_tmp(1) = block_f%row_group
               block_f%pgno = GetMshGroup_Pgno(ptree, 1, group_tmp)
               pgno_bplus = block_f%pgno

               ! compute the partial indices when BP is shared by double number of processes
               ii_sch = ceiling_safe(ii/2d0)
               block_inv => ho_bf1%levels(level_c)%BP_inverse(ii_sch)%LL(1)%matrices_block(1)
               block_f%pgno_db = block_inv%pgno

               block_f%M = msh%basis_group(block_f%row_group)%tail - msh%basis_group(block_f%row_group)%head + 1
               block_f%N = msh%basis_group(block_f%col_group)%tail - msh%basis_group(block_f%col_group)%head + 1
               block_f%headm = msh%basis_group(block_f%row_group)%head
               block_f%headn = msh%basis_group(block_f%col_group)%head

               call ComputeParallelIndices(block_f, block_f%pgno, ptree, msh)
               ! call ComputeParallelIndices(block_f,block_f%pgno_db,ptree,msh,1)
               ! if(block_f%M==2500)write(*,*)ptree%myID,block_f%pgno,block_f%pgno_db,block_f%N_loc,block_f%N_loc_db,'eref'

               block_f%style = 2
               allocate (ho_bf1%levels(level_c)%BP(ii)%LL(1)%boundary_map(1,1))
               ho_bf1%levels(level_c)%BP(ii)%LL(1)%boundary_map(1,1) = block_f%col_group
               ho_bf1%levels(level_c)%BP(ii)%Lplus = 0

               group = floor((ii - 1 + 2**level_c)/2d0)
               sortdirec = NINT(msh%basis_group(group)%boundary(1))
               seperator = msh%basis_group(group)%boundary(2)

               do ll = 1, LplusMax - 1
                  if (ho_bf1%levels(level_c)%BP(ii)%LL(ll)%Nbound > 0) then
                     ho_bf1%levels(level_c)%BP(ii)%Lplus = ho_bf1%levels(level_c)%BP(ii)%Lplus + 1
                     call assert(ho_bf1%levels(level_c)%BP(ii)%Lplus <= LplusMax, 'increase LplusMax')
                     ! write(*,*)'nini',level_c,ho_bf1%Maxlevel - ho_bf1%levels(level_c)%BP(ii)%LL(ll)%matrices_block(1)%level,option%lnoBP,ll

                     block_f => ho_bf1%levels(level_c)%BP(ii)%LL(ll)%matrices_block(1)

                     if (ho_bf1%Maxlevel - block_f%level < option%lnoBP .or. ll == LplusMax - 1 .or. block_f%level_butterfly == 0) then
                        ho_bf1%levels(level_c)%BP(ii)%LL(ll + 1)%Nbound = 0
                     else
                        ! write(*,*)'gggggg'
                        ! level_butterfly = int((ho_bf1%Maxlevel - ho_bf1%levels(level_c)%BP(ii)%LL(ll)%matrices_block(1)%level)/2)*2
                        level_butterfly = block_f%level_butterfly
                        level_BP = ho_bf1%levels(level_c)%BP(ii)%level
                        levelm = ceiling_safe(dble(level_butterfly)/2d0)
                        groupm_start = block_f%row_group*2**levelm
                        Nboundall = 2**(block_f%level + levelm - level_BP)
                        allocate (ho_bf1%levels(level_c)%BP(ii)%LL(ll + 1)%boundary_map(Nboundall,1))
                        ho_bf1%levels(level_c)%BP(ii)%LL(ll + 1)%boundary_map = -1
                        ho_bf1%levels(level_c)%BP(ii)%LL(ll + 1)%Nbound = 0

                        do bb = 1, ho_bf1%levels(level_c)%BP(ii)%LL(ll)%Nbound
                           blocks => ho_bf1%levels(level_c)%BP(ii)%LL(ll)%matrices_block(bb)

                           allocate (Centroid_M(2**levelm, Dimn))
                           allocate (Isboundary_M(2**levelm))
                           Isboundary_M = 0
                           Centroid_M = 0

                           do index_i_m = 1, 2**levelm
                              group_m = blocks%row_group   ! Note: row_group and col_group interchanged here
                              group_m = group_m*2**levelm - 1 + index_i_m

                              CNT = 0
                              if (option%xyzsort == CKD) then
                                 do nn = msh%basis_group(group_m)%head, msh%basis_group(group_m)%tail
                                    measure = abs(msh%xyz(sortdirec, msh%new2old(nn)) - seperator)
                                    if (measure < option%touch_para) then
                                       Isboundary_M(index_i_m) = 1
                                       CNT = CNT + 1
                                       Centroid_M(index_i_m, 1:Dimn) = Centroid_M(index_i_m, 1:Dimn) + msh%xyz(1:Dimn, msh%new2old(nn))
                                    end if
                                 end do
                                 if (Isboundary_M(index_i_m) == 1) Centroid_M(index_i_m, :) = Centroid_M(index_i_m, :)/CNT

                                 ! if(blocks%col_group==8 .or. blocks%col_group==9)then
                                 ! write(*,*)'wocaoo',group_m,Isboundary_M(index_i_m),CNT,sortdirec,seperator
                                 ! endif

                              end if
                           end do

                           allocate (Centroid_N(2**(level_butterfly - levelm), Dimn))
                           allocate (Isboundary_N(2**(level_butterfly - levelm)))
                           Isboundary_N = 0
                           Centroid_N = 0

                           do index_j_m = 1, 2**(level_butterfly - levelm)
                              group_n = blocks%col_group
                              group_n = group_n*2**(level_butterfly - levelm) - 1 + index_j_m

                              CNT = 0
                              if (option%xyzsort == CKD) then
                                 do nn = msh%basis_group(group_n)%head, msh%basis_group(group_n)%tail
                                    measure = abs(msh%xyz(sortdirec, msh%new2old(nn)) - seperator)
                                    if (measure < option%touch_para) then
                                       Isboundary_N(index_j_m) = 1
                                       CNT = CNT + 1

                                       Centroid_N(index_j_m, 1:Dimn) = Centroid_N(index_j_m, 1:Dimn) + msh%xyz(1:Dimn, msh%new2old(nn))
                                    end if
                                 end do
                                 if (Isboundary_N(index_j_m) == 1) Centroid_N(index_j_m, :) = Centroid_N(index_j_m, :)/CNT
                              end if
                           end do

                           ! if(level_c==1)then
                           ! ! write(*,*)Isboundary_N,Isboundary_M
                           ! do kk=1,2**levelm
                           ! if(Isboundary_M(kk)==1)then
                           ! ! write(*,*)Centroid_M(kk,1),Centroid_M(kk,2),Centroid_M(kk,3)
                           ! write(777,*)Centroid_M(kk,1),Centroid_M(kk,2),Centroid_M(kk,3)
                           ! end if
                           ! end do

                           ! do kk=1,2**(level_butterfly-levelm)
                           ! if(Isboundary_N(kk)==1)then
                           ! write(777,*)Centroid_N(kk,1),Centroid_N(kk,2),Centroid_N(kk,3)
                           ! end if
                           ! end do
                           ! end if

                           do index_i_m = 1, 2**levelm
                              group_m = blocks%row_group   ! Note: row_group and col_group interchanged here
                              group_m = group_m*2**levelm - 1 + index_i_m

                              if (Isboundary_M(index_i_m) == 1) then
                                 ho_bf1%levels(level_c)%BP(ii)%LL(ll + 1)%Nbound = ho_bf1%levels(level_c)%BP(ii)%LL(ll + 1)%Nbound + 1
                                 dist = 100000000d0
                                 do index_j_m = 1, 2**(level_butterfly - levelm)
                                    group_n = blocks%col_group
                                    group_n = group_n*2**(level_butterfly - levelm) - 1 + index_j_m

                                    ! if(blocks%col_group==8 .or. blocks%col_group==9)then
                                    ! write(*,*)group_m,group_n,sqrt(sum((Centroid_N(index_j_m,:)-Centroid_M(index_i_m,:))**2d0)),'nima'
                                    ! end        if

                                    if (Isboundary_N(index_j_m) == 1) then
                                       if (dist > sqrt(sum((Centroid_N(index_j_m, :) - Centroid_M(index_i_m, :))**2d0))) then
                                          ! if(level_c==1)write(*,*)index_i_m,index_j_m
                                          dist = sqrt(sum((Centroid_N(index_j_m, :) - Centroid_M(index_i_m, :))**2d0))
                                          ho_bf1%levels(level_c)%BP(ii)%LL(ll + 1)%boundary_map(group_m - groupm_start + 1,1) = group_n
                                       end if
                                    end if
                                 end do
                              end if
                           enddo
                           deallocate (Isboundary_M)
                           deallocate (Isboundary_N)
                           deallocate (Centroid_M)
                           deallocate (Centroid_N)

                        end do

                        if (ho_bf1%levels(level_c)%BP(ii)%LL(ll + 1)%Nbound > 1) then
                           ! write(*,*)level_c,ii,ll,ho_bf1%levels(level_c)%BP(ii)%LL(1)%matrices_block(1)%col_group,ho_bf1%levels(level_c)%BP(ii)%LL(1)%matrices_block(1)%row_group,ho_bf1%levels(level_c)%BP(ii)%LL(ll+1)%Nbound,'niamaa'
                        endif

                        call assert(ho_bf1%levels(level_c)%BP(ii)%LL(ll + 1)%Nbound > 0, 'why is no boundary group detected')

                        allocate (ho_bf1%levels(level_c)%BP(ii)%LL(ll + 1)%matrices_block(ho_bf1%levels(level_c)%BP(ii)%LL(ll + 1)%Nbound))

                        cnt = 0
                        do bb = 1, Nboundall
                           if (ho_bf1%levels(level_c)%BP(ii)%LL(ll + 1)%boundary_map(bb,1) /= -1) then
                              cnt = cnt + 1
                              group_m = bb + groupm_start - 1
                              group_n = ho_bf1%levels(level_c)%BP(ii)%LL(ll + 1)%boundary_map(bb,1)
                              blocks => ho_bf1%levels(level_c)%BP(ii)%LL(ll + 1)%matrices_block(cnt)
                              blocks%row_group = group_m
                              blocks%col_group = group_n
                              blocks%level = GetTreelevel(group_m) - 1
                              ! blocks%level_butterfly = int((ho_bf1%Maxlevel - blocks%level)/2)*2
                              blocks%level_butterfly = 0 ! only two layer butterfly plus here
                              group_tmp(1) = group_m
                              blocks%pgno = GetMshGroup_Pgno(ptree,1,group_tmp)
                              do while (blocks%pgno > pgno_bplus)
                                 if (level_butterfly < ptree%nlevel - GetTreelevel(blocks%pgno)) exit
                                 blocks%pgno = blocks%pgno/2
                              enddo

                              blocks%pgno_db = blocks%pgno
                              blocks%M = msh%basis_group(group_m)%tail - msh%basis_group(group_m)%head + 1
                              blocks%N = msh%basis_group(group_n)%tail - msh%basis_group(group_n)%head + 1
                              blocks%headm = msh%basis_group(group_m)%head
                              blocks%headn = msh%basis_group(group_n)%head

                              blocks%style = 2
                              call ComputeParallelIndices(blocks, blocks%pgno, ptree, msh)
                              ! call ComputeParallelIndices(blocks,blocks%pgno_db,ptree,msh,1)
                           end if
                        end do
                     end if
                  else
                     exit
                  end if
               end do

               ! write(*,*)level_c,ii,ho_bf1%levels(level_c)%BP(ii)%Lplus,'gaogao '

               if (mod(ii, 2) == 1) then  ! in the beginning only even block hold information about the schur complement
                  ii_sch = ceiling_safe(ii/2d0)

                  allocate (ho_bf1%levels(level_c)%BP_inverse_schur(ii_sch)%LL(LplusMax))
                  ho_bf1%levels(level_c)%BP_inverse_schur(ii_sch)%Lplus = ho_bf1%levels(level_c)%BP(ii)%Lplus
                  do ll = 1, LplusMax
                     ho_bf1%levels(level_c)%BP_inverse_schur(ii_sch)%LL(ll)%Nbound = 0
                  end do

                  ho_bf1%levels(level_c)%BP_inverse_schur(ii_sch)%LL(1)%Nbound = 1

                  allocate (ho_bf1%levels(level_c)%BP_inverse_schur(ii_sch)%LL(1)%boundary_map(1,1))
                  ho_bf1%levels(level_c)%BP_inverse_schur(ii_sch)%LL(1)%boundary_map(1,1) = ho_bf1%levels(level_c)%BP(ii)%row_group

                  do ll = 1, LplusMax - 1
                     if (ho_bf1%levels(level_c)%BP(ii)%LL(ll)%Nbound > 0) then

                        ho_bf1%levels(level_c)%BP_inverse_schur(ii_sch)%LL(ll)%rankmax = 0
                        ho_bf1%levels(level_c)%BP_inverse_schur(ii_sch)%LL(ll)%Nbound = ho_bf1%levels(level_c)%BP(ii)%LL(ll)%Nbound

                        allocate (ho_bf1%levels(level_c)%BP_inverse_schur(ii_sch)%LL(ll)%matrices_block(ho_bf1%levels(level_c)%BP_inverse_schur(ii_sch)%LL(ll)%Nbound))

                        do bb = 1, ho_bf1%levels(level_c)%BP_inverse_schur(ii_sch)%LL(ll)%Nbound
                           block_f => ho_bf1%levels(level_c)%BP(ii)%LL(ll)%matrices_block(bb)
                           block_sch => ho_bf1%levels(level_c)%BP_inverse_schur(ii_sch)%LL(ll)%matrices_block(bb)

                           row_group = block_f%row_group

                           block_sch%row_group = row_group
                           block_sch%col_group = row_group
                           group_tmp(1) = row_group
                           group_tmp_1(1) = INT(row_group/2d0)
                           if (GetMshGroup_Pgno(ptree, 1, group_tmp) /=  GetMshGroup_Pgno(ptree, 1, group_tmp_1)) then
                              block_sch%pgno = GetMshGroup_Pgno(ptree, 1, group_tmp_1)
                           else
                              block_sch%pgno = GetMshGroup_Pgno(ptree, 1, group_tmp)
                           end if

                           block_sch%style = block_f%style
                           block_sch%level = block_f%level
                           block_sch%level_butterfly = block_f%level_butterfly

                           block_sch%M = msh%basis_group(row_group)%tail - msh%basis_group(row_group)%head + 1
                           block_sch%N = msh%basis_group(row_group)%tail - msh%basis_group(row_group)%head + 1
                           block_sch%headm = msh%basis_group(row_group)%head
                           block_sch%headn = msh%basis_group(row_group)%head
                           call ComputeParallelIndices(block_sch, block_sch%pgno, ptree, msh)
                        end do

                        if (ho_bf1%levels(level_c)%BP(ii)%LL(ll + 1)%Nbound == 0) then
                           ho_bf1%levels(level_c)%BP_inverse_schur(ii_sch)%LL(ll + 1)%Nbound = 0
                        else
                           level_butterfly = ho_bf1%levels(level_c)%BP_inverse_schur(ii_sch)%LL(ll)%matrices_block(1)%level_butterfly
                           level_BP = ho_bf1%levels(level_c)%BP_inverse_schur(ii_sch)%level
                           levelm = ceiling_safe(dble(level_butterfly)/2d0)
                           groupm_start = ho_bf1%levels(level_c)%BP_inverse_schur(ii_sch)%LL(ll)%matrices_block(1)%row_group*2**levelm
                           Nboundall = 2**(ho_bf1%levels(level_c)%BP_inverse_schur(ii_sch)%LL(ll)%matrices_block(1)%level + levelm - level_BP)

                           allocate (ho_bf1%levels(level_c)%BP_inverse_schur(ii_sch)%LL(ll + 1)%boundary_map(Nboundall,1))

                           ho_bf1%levels(level_c)%BP_inverse_schur(ii_sch)%LL(ll + 1)%boundary_map = ho_bf1%levels(level_c)%BP(ii)%LL(ll + 1)%boundary_map
                           do bb = 1, Nboundall
                              if (ho_bf1%levels(level_c)%BP_inverse_schur(ii_sch)%LL(ll + 1)%boundary_map(bb,1) /= -1) then
                                 ho_bf1%levels(level_c)%BP_inverse_schur(ii_sch)%LL(ll + 1)%boundary_map(bb,1) = bb + groupm_start - 1
                              end if
                           end do
                        end if
                     else
                        exit
                     end if
                  end do

               end if

               ! ! if(level_c==1 .and. ii==1)then

               ! write(strings , *) 2*dimn
               ! ! write(177,*)'Bplus:', level_c,ii
               ! do ll=1,ho_bf1%levels(level_c)%BP(ii)%Lplus
               ! ! write(*,*)ho_bf1%levels(level_c)%BP(ii)%LL(ll)%Nbound,'ddd'
               ! do bb = 1,ho_bf1%levels(level_c)%BP(ii)%LL(ll)%Nbound
               ! write(177,'(I3,I7,I3,I3,'//TRIM(strings)//'Es16.7)')level_c,ii,ll,ho_bf1%levels(level_c)%BP(ii)%LL(ll)%matrices_block(bb)%level,msh%basis_group(ho_bf1%levels(level_c)%BP(ii)%LL(ll)%matrices_block(bb)%row_group)%center(1:dimn),msh%basis_group(ho_bf1%levels(level_c)%BP(ii)%LL(ll)%matrices_block(bb)%col_group)%center(1:dimn)
               ! end do
               ! end do
               ! ! end if
            end if
            ! end if

            call Bplus_copy(ho_bf1%levels(level_c)%BP(ii), ho_bf1%levels(level_c)%BP_inverse_update(ii))

         end do
      end do

      msh%idxs = ho_bf1%levels(1)%BP_inverse(1)%LL(1)%matrices_block(1)%N_p(ptree%MyID - ptree%pgrp(1)%head + 1, 1)
      msh%idxe = ho_bf1%levels(1)%BP_inverse(1)%LL(1)%matrices_block(1)%N_p(ptree%MyID - ptree%pgrp(1)%head + 1, 2)

      if (allocated(msh%xyz)) then
         call LogMemory(stats, - SIZEOF(msh%xyz)/1024.0d3)
         ! deallocate (msh%xyz)
      endif

   end subroutine HODLR_structuring

   subroutine Hmat_structuring(h_mat, option, msh, ker, ptree, stats)

      implicit none

      type(Hmat)::h_mat
      type(Hoption)::option
      type(mesh)::msh
      type(kernelquant)::ker
      type(proctree)::ptree
      type(Hstat)::stats
      integer i, j, ii, jj, iii, jjj, k, kk, kkk
      integer level, edge, node, patch, group, group_m, group_n, group_tmp(1)
      integer mm, nn, num_blocks,group_start,gg
      type(matrixblock), pointer :: blocks
      type(matrixblock) :: blocks_dummy
      integer Maxgrp, ierr, row_group, col_group
      integer nprow,npcol,myrow,mycol,myArows,myAcols,mypgno

      msh%idxs = 1000000000
      msh%idxe = -1000000000
      h_mat%myArows=0
      h_mat%myAcols=0

      nprow = ptree%pgrp(1)%nprow
      npcol = ptree%pgrp(1)%npcol
      ii = max(nprow,npcol)
      level = 0
      do while (2**level<ii)
         level = level + 1
      enddo

      if(option%format==BLR)then ! Maxlevel-hextralevel is the level for defining B-LR/B-BF blocks, the butterfly level of each B-BF block is option%hextralevel
         msh%Dist_level = max(min(h_mat%Maxlevel,level),h_mat%Maxlevel-option%hextralevel)
         h_mat%Dist_level = max(min(h_mat%Maxlevel,level),h_mat%Maxlevel-option%hextralevel)
      else
         level =level + option%hextralevel ! hextralevel is the extra number of refinement levels used to determine the top-level compressed blocks
         msh%Dist_level = min(h_mat%Maxlevel,level)
         h_mat%Dist_level = min(h_mat%Maxlevel,level)
      endif


      Maxgrp = 2**(ptree%nlevel) - 1
      do level = h_mat%Maxlevel, h_mat%Maxlevel
         do group = 2**level, 2**(level + 1) - 1
            group_tmp(1) = group
            if(ptree%pgrp(GetMshGroup_Pgno(ptree, 1, group_tmp))%head==ptree%MyID)then
               msh%idxs = min(msh%idxs,msh%basis_group(group)%head)
               msh%idxe = max(msh%idxe,msh%basis_group(group)%tail)
               mypgno = GetMshGroup_Pgno(ptree, 1, group_tmp)
            endif
         enddo
      enddo

      h_mat%N = msh%Nunk
      h_mat%idxs = msh%idxs
      h_mat%idxe = msh%idxe

      blocks_dummy%pgno=1
      blocks_dummy%M=h_mat%N
      blocks_dummy%N=h_mat%N
      blocks_dummy%row_group=1
      blocks_dummy%col_group=1
      blocks_dummy%level=0
      call ComputeParallelIndices(blocks_dummy, blocks_dummy%pgno, ptree, msh)
      allocate(h_mat%N_p(size(blocks_dummy%N_p,1),size(blocks_dummy%N_p,2)))
      h_mat%N_p = blocks_dummy%N_p
      deallocate(blocks_dummy%N_p)
      deallocate(blocks_dummy%M_p)

      num_blocks = 2**msh%Dist_level
      allocate (h_mat%basis_group(num_blocks))
      group_start = num_blocks - 1
      do gg=1,num_blocks
         h_mat%basis_group(gg)%head = msh%basis_group(gg+group_start)%head
         h_mat%basis_group(gg)%tail = msh%basis_group(gg+group_start)%tail
      enddo

      allocate (stats%leafs_of_level(0:h_mat%Maxlevel))
      stats%leafs_of_level = 0

      allocate (stats%Add_random_CNT(0:h_mat%Maxlevel))
      stats%Add_random_CNT = 0
      allocate (stats%Add_random_Time(0:h_mat%Maxlevel))
      stats%Add_random_Time = 0
      allocate (stats%Mul_random_CNT(0:h_mat%Maxlevel))
      stats%Mul_random_CNT = 0
      allocate (stats%Mul_random_Time(0:h_mat%Maxlevel))
      stats%Mul_random_Time = 0
      allocate (stats%XLUM_random_CNT(0:h_mat%Maxlevel))
      stats%XLUM_random_CNT = 0
      allocate (stats%XLUM_random_Time(0:h_mat%Maxlevel))
      stats%XLUM_random_Time = 0

      call blacs_gridinfo_wrp(ptree%pgrp(1)%ctxt, nprow, npcol, myrow, mycol)
      if (myrow /= -1 .and. mycol /= -1) then

         num_blocks = 2**msh%Dist_level
         myArows = numroc_wp(num_blocks, 1, myrow, 0, nprow)
         myAcols = numroc_wp(num_blocks, 1, mycol, 0, npcol)
         h_mat%myArows = myArows
         h_mat%myAcols = myAcols

         allocate (h_mat%Local_blocks(myAcols, myArows))
         if (option%ErrSol == 1 .or. option%precon > 1) then ! no need to save the forward operator if ErrSol=0 and precon=1
            allocate (h_mat%Local_blocks_copy(myAcols, myArows))
         endif
         do i = 1, myArows
            call l2g(i, myrow, num_blocks, nprow, 1, ii)
            do j = 1, myAcols
               call l2g(j, mycol, num_blocks, npcol, 1, jj)
               blocks => h_mat%Local_blocks(j, i)
               blocks%level = msh%Dist_level
               blocks%row_group = num_blocks + ii - 1
               blocks%col_group = num_blocks + jj - 1

               if (blocks%level > option%LRlevel) then
                  blocks%level_butterfly = 0 ! low rank below LRlevel
               else
                  blocks%level_butterfly = min(h_mat%Maxlevel,option%LRlevel) - blocks%level   ! butterfly
               endif

               nullify (blocks%father)
               row_group = blocks%row_group
               col_group = blocks%col_group
               blocks%pgno = mypgno
               blocks%M = msh%basis_group(row_group)%tail - msh%basis_group(row_group)%head + 1
               blocks%N = msh%basis_group(col_group)%tail - msh%basis_group(col_group)%head + 1
               blocks%headm = msh%basis_group(row_group)%head
               blocks%headn = msh%basis_group(col_group)%head
               call ComputeParallelIndices(blocks, blocks%pgno, ptree, msh)
               call Hmat_construct_local_tree(blocks, option, stats, msh, ker, ptree, h_mat%Maxlevel)
            enddo
         enddo
      endif

      call MPI_allreduce(MPI_IN_PLACE, stats%leafs_of_level(0:h_mat%Maxlevel), h_mat%Maxlevel + 1, MPI_integer, MPI_sum, ptree%Comm, ierr)


      if (ptree%MyID == Main_ID .and. option%verbosity >= 0) then
         do level = 1, h_mat%Maxlevel
            write (*, *) "Level:", level, stats%leafs_of_level(level)
         enddo
      endif

      call Hmat_assign_admissible(h_mat, 1, 1, 0, option, stats, msh, ker, ptree)
      call Hmat_compute_colorset(h_mat, option, stats, msh, ker, ptree)



      allocate (h_mat%lstblks(0:h_mat%Maxlevel))
      do level = 0, h_mat%Maxlevel
         h_mat%lstblks(level) = list()
      enddo

      do i = 1, h_mat%myArows
         do j = 1, h_mat%myAcols
            blocks => h_mat%Local_blocks(j, i)
            call Hmat_GetBlkLst(blocks, ptree, h_mat%lstblks,h_mat%Maxlevel)
         enddo
      enddo

      do level = 0, h_mat%Maxlevel
         call MergeSort(h_mat%lstblks(level)%head, node_score_block_ptr_row)
      enddo


      !>***************************************************************************************

      if (allocated(msh%xyz)) then
         call LogMemory(stats, - SIZEOF(msh%xyz)/1024.0d3)
         ! deallocate (msh%xyz)
      endif

      return

   end subroutine Hmat_structuring




   recursive subroutine Hmat_assign_admissible(h_mat, group_m, group_n, level, option, stats, msh, ker, ptree)

      implicit none

      type(Hmat)::h_mat
      integer group_m, group_n, group_m_c, group_n_c, i, j, k, level,ll, group_start
      type(Hoption)::option
      type(Hstat)::stats
      type(mesh)::msh
      type(kernelquant)::ker
      type(proctree)::ptree
      type(ipair)::p

      if(level==0)then
         allocate(h_mat%admissibles(msh%Maxgroup))
         call LogMemory(stats, SIZEOF(h_mat%admissibles)/1024.0d3)
      endif

      if (level >= msh%Dist_level .and. near_or_far_user(group_m, group_n, msh, option, ker, option%near_para) == 1) then
         p%i=group_n
         p%j=2
         call append(h_mat%admissibles(group_m), p)
         call LogMemory(stats, SIZEOF(p)/1024.0d3)
      else
         p%i=group_n
         p%j=1
         call append(h_mat%admissibles(group_m), p)
         call LogMemory(stats, SIZEOF(p)/1024.0d3)
         if (level == h_mat%Maxlevel) then
         else
            do j = 1, 2
               do i = 1, 2
                  group_m_c = group_m*2+i-1
                  group_n_c = group_n*2+j-1
                  call Hmat_assign_admissible(h_mat, group_m_c, group_n_c, level+1, option, stats, msh, ker, ptree)
               enddo
            enddo
         endif
      endif

      if(level==0)then
         do ll=0,h_mat%Maxlevel
            group_start = 2**ll - 1
            do i = 1, 2**ll
               call MergeSort(h_mat%admissibles(group_start+i)%head, nod_score_ipair)
               ! if(ptree%MyID==Main_ID)write(*,*)'admissibles: ',group_start+i,h_mat%admissibles(group_start+i)%num_nods
            enddo

         enddo

      endif

      return

   end subroutine Hmat_assign_admissible



   subroutine Hmat_compute_colorset(h_mat, option, stats, msh, ker, ptree)

      implicit none

      type(Hmat)::h_mat
      integer group_m, group_n, group_m_c, group_n_c, i, j, k, ii, jj, level,ll, group_start,mm,nn,nnz,num_colors, max_admissibles, ierr
      type(Hoption)::option
      type(Hstat)::stats
      type(mesh)::msh
      type(kernelquant)::ker
      type(proctree)::ptree
      type(list),allocatable::graph_color(:)

      type(nod), pointer::curr, curc
      class(*), pointer::ptrr, ptrc
      integer,allocatable::row_ptr(:),col_ind(:)
      type(ipair)::p

      if(ptree%MyID==Main_ID)then
         allocate(h_mat%colorsets(0:h_mat%Maxlevel))
         call LogMemory(stats, SIZEOF(h_mat%colorsets)/1024.0d3)
         do level=0,h_mat%Maxlevel
            allocate(graph_color(2**level))
            group_start = 2**level - 1
            h_mat%colorsets(level)%idx = 0
            do i = 1, 2**level
               group_m = group_start + i
               curr => h_mat%admissibles(group_m)%head
               do mm = 1, h_mat%admissibles(group_m)%num_nods
                  ptrr=>curr%item
                  select type (ptrr)
                  type is (ipair)
                     ii = ptrr%i - group_start
                     curc => h_mat%admissibles(group_m)%head
                     do nn = 1, h_mat%admissibles(group_m)%num_nods
                        ptrc=>curc%item
                        select type (ptrc)
                        type is (ipair)
                           jj = ptrc%i - group_start
                           call append(graph_color(ii),jj)
                           h_mat%colorsets(level)%idx = max(h_mat%colorsets(level)%idx,ptrc%j) ! record the maximum admissible values at each level
                        end select
                        curc => curc%next
                     enddo
                  end select
                  curr => curr%next
               enddo
            enddo

            allocate(row_ptr(2**level+1))
            row_ptr(1)=1
            nnz=0
            do i = 1, 2**level
               call MergeSortUnique(graph_color(i), nod_score_integer)
               nnz = nnz + graph_color(i)%num_nods
               row_ptr(i+1) = row_ptr(i) + graph_color(i)%num_nods
            enddo

            allocate(col_ind(nnz))
            nnz=0
            do i = 1, 2**level
               curc => graph_color(i)%head
               do nn = 1, graph_color(i)%num_nods
                  ptrc=>curc%item
                  select type (ptrc)
                  type is (integer)
                     nnz = nnz +1
                     col_ind(nnz) = ptrc
                  end select
                  curc => curc%next
               enddo
            enddo

            h_mat%colorsets(level)%num_nods= 2**level
            allocate(h_mat%colorsets(level)%dat(2**level))
            call LogMemory(stats, SIZEOF(h_mat%colorsets(level)%dat)/1024.0d3)
            call get_graph_colors_JP(2**level,row_ptr,col_ind,h_mat%colorsets(level)%dat)
            call MPI_Bcast(h_mat%colorsets(level)%dat, 2**level, MPI_INTEGER, Main_ID, ptree%pgrp(1)%Comm, ierr) ! this broadcast is needed as the JP algorithm is randomized.
            call MPI_Bcast(h_mat%colorsets(level)%idx, 1, MPI_INTEGER, Main_ID, ptree%pgrp(1)%Comm, ierr)

            do i = 1, 2**level
               call list_finalizer(graph_color(i))
            enddo
            deallocate(graph_color)
            deallocate(row_ptr)
            deallocate(col_ind)
         enddo
      else
         allocate(h_mat%colorsets(0:h_mat%Maxlevel))
         call LogMemory(stats, SIZEOF(h_mat%colorsets)/1024.0d3)
         do level=0,h_mat%Maxlevel
            h_mat%colorsets(level)%num_nods= 2**level
            allocate(h_mat%colorsets(level)%dat(2**level))
            call MPI_Bcast(h_mat%colorsets(level)%dat, 2**level, MPI_INTEGER, Main_ID, ptree%pgrp(1)%Comm, ierr) ! this broadcast is needed as the JP algorithm is randomized.
            call MPI_Bcast(h_mat%colorsets(level)%idx, 1, MPI_INTEGER, Main_ID, ptree%pgrp(1)%Comm, ierr)
         enddo
      endif

      do group_m=1,msh%Maxgroup
         call list_finalizer(h_mat%admissibles(group_m))
         call LogMemory(stats, -SIZEOF(p)*h_mat%admissibles(group_m)%num_nods/1024.0d3)
      enddo
      call LogMemory(stats, -SIZEOF(h_mat%admissibles)/1024.0d3)
      deallocate(h_mat%admissibles)


   end subroutine Hmat_compute_colorset


end module BPACK_structure

! C bindings of the structured-plate problem of EMSURF_Plate_Module.f90 for the C++ driver EMSURF_Plate_Driver.cpp
! (formats 1, 2 and 7 through the C interface): problem set-up, coordinates of the grid unknowns, the entry and
! block callbacks, the plane-wave right-hand side and a residual on sampled rows of the exact matrix.
module EMSURF_PLATE_C_BINDINGS
   use, intrinsic :: iso_c_binding
   use z_BPACK_DEFS
   use EMSURF_MODULE
   use EMSURF_PLATE_MODULE
#ifdef HAVE_OPENMP
   use omp_lib
#endif
   implicit none

   type(quant_PLATE), target, save :: quant_c
   integer, save :: myid_c = 0
   integer(kind=8), save :: nentries_c = 0, ncalls_c = 0 ! entries and calls of the block callback on this rank
   ! the unknowns of the solver: kmap_c(m) is the grid unknown of the unknown m. Without compact, all nkeep_c = Nunk grid
   ! unknowns; with compact = 1 only the RWG functions (and, for the augmented EFIE, the charges of the triangles) on the
   ! metal: the dummy unknowns of the rim and of a mask are left out, so that a structure that covers part of the plate is
   ! solved on its own unknowns (the tensor forest needs the full grid and keeps them as identity rows)
   integer, save :: nkeep_c = 0
   integer, allocatable, save :: kmap_c(:)

contains

   subroutine plate_initialize_c(L, freq, h, curv, quad, aefie, cfie_alpha, fast_entry, inc_theta, inc_phi, pol, mask, mask_cell, compact, mpi_fcomm) bind(C)
      integer(c_int), value :: L, quad, aefie, fast_entry, pol, mask, mask_cell, compact, mpi_fcomm
      real(c_double), value :: freq, h, curv, cfie_alpha, inc_theta, inc_phi
      type(z_proctree) :: ptree
      integer :: ierr, g, cls, id, pass
      logical :: keep
      quant_c%L = L
      quant_c%mask = mask
      quant_c%mask_cell = mask_cell
      quant_c%N = L ! (the leaf of the per-dimension trees of the tensor forest; unused here)
      quant_c%freq = freq
      quant_c%h = h
      quant_c%curv = curv
      quant_c%quad = quad
      quant_c%aefie = aefie
      quant_c%cfie_alpha = cfie_alpha
      quant_c%fast_entry = fast_entry
      quant_c%inc_theta = inc_theta
      quant_c%inc_phi = inc_phi
      quant_c%pol = pol
      call MPI_Comm_rank(mpi_fcomm, myid_c, ierr)
      ptree%MyID = myid_c
      ptree%Comm = mpi_fcomm
      call geo_modeling_PLATE(quant_c, ptree)
      if (allocated(kmap_c)) deallocate (kmap_c)
      do pass = 1, 2
         nkeep_c = 0
         do g = 1, quant_c%Nunk
            call unknown_of_PLATE(g, cls, id)
            keep = .true.
            if (compact == 1) then
               if (cls <= 3) then
                  keep = id > 0
               else
                  keep = quant_c%tmask(id) == 1
               endif
            endif
            if (keep) then
               nkeep_c = nkeep_c + 1
               if (pass == 2) kmap_c(nkeep_c) = g
            endif
         enddo
         if (pass == 1) allocate (kmap_c(max(nkeep_c, 1)))
      enddo
      if (myid_c == 0 .and. compact == 1) write (*, '(A,I10,A,I10,A)') ' plate: compact numbering:', nkeep_c, ' unknowns of the structure of', quant_c%Nunk, ' grid unknowns'
      nentries_c = 0
      ncalls_c = 0
   end subroutine plate_initialize_c

   subroutine plate_get_problem_size_c(nunk, ncls) bind(C)
      integer(c_int), intent(out) :: nunk, ncls
      nunk = nkeep_c
      ncls = quant_c%ncls
   end subroutine plate_get_problem_size_c

   subroutine plate_get_scalars_c(minedge, wavenumber) bind(C)
      real(c_double), intent(out) :: minedge, wavenumber
      minedge = quant_c%em%minedgelength
      wavenumber = quant_c%wavenum
   end subroutine plate_get_scalars_c

   !**** point of the unknown m (grid unknown g = kmap_c(m)): the midpoint of its edge (also for a dummy unknown, whose edge is on the rim
   ! of the plate), or the centroid of its triangle
   subroutine plate_get_coordinates_c(coordinates) bind(C)
      real(c_double), intent(out) :: coordinates(3, *)
      integer :: g, c, s, i, j, L, L2, m
      real(kind=8) :: a, b
      L = quant_c%L
      L2 = L*L
      do m = 1, nkeep_c
         g = kmap_c(m)
         c = (g - 1)/L2 + 1
         s = mod(g - 1, L2)
         i = mod(s, L) + 1
         j = s/L + 1
         select case (c)
         case (1) ! top edge of the cell
            a = i - 0.5d0; b = j
         case (2) ! right edge of the cell
            a = i; b = j - 0.5d0
         case (3) ! diagonal of the cell
            a = i - 0.5d0; b = j - 0.5d0
         case (4) ! lower-left triangle
            a = i - 2d0/3d0; b = j - 2d0/3d0
         case default ! upper-right triangle
            a = i - 1d0/3d0; b = j - 1d0/3d0
         end select
         call plate_point(quant_c, a, b, coordinates(:, m))
      enddo
   end subroutine plate_get_coordinates_c

   subroutine plate_entry_c(m, n, value, context) bind(C)
      integer(c_int), intent(in) :: m, n
      complex(c_double_complex), intent(out) :: value
      type(c_ptr), value :: context
      value = Zentry_PLATE_g(quant_c, kmap_c(m), kmap_c(n))
   end subroutine plate_entry_c

   !**** class (1..ncls) and edge (classes 1 to 3; 0: dummy) or triangle (classes 4, 5) of the grid unknown g
   subroutine unknown_of_PLATE(g, cls, id)
      integer, intent(in) :: g
      integer, intent(out) :: cls, id
      integer :: L2, s
      L2 = quant_c%L**2
      cls = (g - 1)/L2 + 1
      s = mod(g - 1, L2) + 1
      if (cls <= 3) then
         id = quant_c%eid(s, cls)
      else
         id = tri_of_PLATE(s, cls)
      endif
   end subroutine unknown_of_PLATE

   !**** block callback: a list of Ninter blocks (rows x columns of grid unknowns), block nn returned column major by
   ! the rank pmaps(pgidx(nn)+1, 3). The entries are those of Zentry_PLATE_g; as in the block evaluator of the tensor
   ! forest (Zelem_tensor_PLATE_block), the quadrature points of the rows and columns are computed once per call and
   ! the entries of well-separated pairs are their point sums. Thread safe (the H2 backend calls it from OpenMP
   ! regions).
   subroutine plate_block_c(Ninter, Nallrows, Nallcols, Nalldat_loc, allrows, allcols, alldat, rowidx, colidx, pgidx, &
      Npmap, pmaps, context) bind(C)
      integer(c_int), intent(in) :: Ninter, Nallrows, Nallcols, Npmap
      integer(c_int64_t), intent(in) :: Nalldat_loc
      integer(c_int), intent(in) :: allrows(*), allcols(*), rowidx(*), colidx(*), pgidx(*), pmaps(*)
      complex(c_double_complex), intent(out) :: alldat(*)
      type(c_ptr), value :: context
      integer :: nn, no, pp, np, nq, ir, jc, ie, nrt, nct, a, b, c, em, en, pr, pc, nr, roff, coff
      integer(kind=8) :: k, ntot
      integer, allocatable :: lro(:), lco(:), rg(:), cg(:), re(:), ce(:), rcl(:), ccl(:)
      integer(kind=8), allocatable :: voff(:)
      real(kind=8), allocatable :: Xr(:, :, :), Rr(:, :, :), Cr(:, :), Nmr(:, :, :), Xc(:, :, :), Rc(:, :, :), Cc(:, :)
      complex(kind=8) :: cst
      logical :: par

      np = quant_c%npt
      nq = quant_c%em%integral_points
      ! the blocks of this rank
      allocate (lro(Ninter + 1), lco(Ninter + 1), voff(Ninter + 1))
      no = 0
      lro(1) = 0
      lco(1) = 0
      voff(1) = 0
      do nn = 1, Ninter
         pp = pgidx(nn) + 1
         if (pmaps(pp)*pmaps(Npmap + pp) /= 1) error stop 'plate_block_c: process grid of more than one process'
         if (pmaps(2*Npmap + pp) == myid_c) then
            no = no + 1
            lro(no + 1) = lro(no) + rowidx(nn)
            lco(no + 1) = lco(no) + colidx(nn)
            voff(no + 1) = voff(no) + int(rowidx(nn), 8)*colidx(nn)
         endif
      enddo
      nrt = lro(no + 1)
      nct = lco(no + 1)
      ntot = voff(no + 1)
      if (ntot > Nalldat_loc) error stop 'plate_block_c: more entries than the buffer holds'
      if (ntot == 0) then
         deallocate (lro, lco, voff)
         return
      endif
      allocate (rg(nrt), cg(nct), re(nrt), ce(nct), rcl(nrt), ccl(nct))
      no = 0
      roff = 0
      coff = 0
      do nn = 1, Ninter
         pp = pgidx(nn) + 1
         if (pmaps(2*Npmap + pp) == myid_c) then
            no = no + 1
            rg(lro(no) + 1:lro(no + 1)) = kmap_c(allrows(roff + 1:roff + rowidx(nn)))
            cg(lco(no) + 1:lco(no + 1)) = kmap_c(allcols(coff + 1:coff + colidx(nn)))
         endif
         roff = roff + rowidx(nn)
         coff = coff + colidx(nn)
      enddo
      do ie = 1, nrt
         call unknown_of_PLATE(rg(ie), rcl(ie), re(ie))
      enddo
      do ie = 1, nct
         call unknown_of_PLATE(cg(ie), ccl(ie), ce(ie))
      enddo
      par = .false.
#ifdef HAVE_OPENMP
      par = .not. omp_in_parallel()
#endif
      if (quant_c%fast_entry == 1) then
         allocate (Xr(3, np, nrt), Rr(3, np, nrt), Cr(np, nrt), Xc(3, np, nct), Rc(3, np, nct), Cc(np, nct))
         if (quant_c%aefie /= 1) allocate (Nmr(3, np, nrt))
#ifdef HAVE_OPENMP
         !$omp parallel do default(shared) private(ie) schedule(static) if(par .and. nrt + nct > 2048)
#endif
         do ie = 1, nrt + nct
            if (ie <= nrt) then
               if (rcl(ie) <= 3) then
                  if (quant_c%aefie /= 1) then
                     call edge_points_PLATE(quant_c, re(ie), Xr(:, :, ie), Rr(:, :, ie), Cr(:, ie), Nmr(:, :, ie))
                  else
                     call edge_points_PLATE(quant_c, re(ie), Xr(:, :, ie), Rr(:, :, ie), Cr(:, ie))
                  endif
               else
                  call tri_points_PLATE(quant_c, re(ie), Xr(:, :, ie), Cr(:, ie))
               endif
            else
               if (ccl(ie - nrt) <= 3) then
                  call edge_points_PLATE(quant_c, ce(ie - nrt), Xc(:, :, ie - nrt), Rc(:, :, ie - nrt), Cc(:, ie - nrt))
               else
                  call tri_points_PLATE(quant_c, ce(ie - nrt), Xc(:, :, ie - nrt), Cc(:, ie - nrt))
               endif
            endif
         enddo
#ifdef HAVE_OPENMP
         !$omp end parallel do
#endif
      endif
      cst = BPACK_junit/(8d0*BPACK_pi**2*quant_c%freq*BPACK_eps0)
#ifdef HAVE_OPENMP
      !$omp parallel do default(shared) private(k, nn, nr, ir, jc, a, b, c, em, en, pr, pc) schedule(dynamic,64) if(par .and. ntot > 256)
#endif
      do k = 1, ntot
         nn = 1
         if (no > 1) then ! block of entry k (binary search)
            a = 1
            b = no
            do while (a < b)
               c = (a + b + 1)/2
               if (voff(c) < k) then
                  a = c
               else
                  b = c - 1
               endif
            enddo
            nn = a
         endif
         nr = lro(nn + 1) - lro(nn)
         ir = lro(nn) + int(mod(k - voff(nn) - 1, int(nr, 8))) + 1
         jc = lco(nn) + int((k - voff(nn) - 1)/nr) + 1
         em = re(ir)
         en = ce(jc)
         pr = rcl(ir)
         pc = ccl(jc)
         if (quant_c%fast_entry == 1 .and. pr <= 3 .and. pc <= 3 .and. em > 0 .and. en > 0) then
            if (edges_touch_PLATE(quant_c, em, en)) then
               alldat(k) = Zentry_PLATE_g(quant_c, rg(ir), cg(jc))
            else if (quant_c%aefie == 1) then
               alldat(k) = quant_c%ascale*Zpoints_vec_PLATE(np, quant_c%wavenum, cst, Xr(:, :, ir), Rr(:, :, ir), Xc(:, :, jc), Rc(:, :, jc))
            else
               alldat(k) = Zpoints_PLATE(np, quant_c%wavenum, cst, Xr(:, :, ir), Rr(:, :, ir), Cr(:, ir), Xc(:, :, jc), Rc(:, :, jc), Cc(:, jc), &
                  quant_c%cfie_alpha, Nmr(:, :, ir))
            endif
         else if (quant_c%fast_entry == 1 .and. quant_c%aefie == 1 .and. pr <= 3 .and. pc > 3 .and. em > 0 .and. quant_c%tmask(max(en, 1)) == 1) then
            if (en == quant_c%em%info_unk(3, em) .or. en == quant_c%em%info_unk(4, em)) then
               alldat(k) = Zentry_PLATE_g(quant_c, rg(ir), cg(jc))
            else
               alldat(k) = quant_c%ascale*quant_c%asig*Zpoints_et_PLATE(np, nq, quant_c%wavenum, cst, Xr(:, :, ir), Cr(:, ir), Xc(:, :, jc), Cc(:, jc))
            endif
         else ! dummy unknowns, the sparse blocks of the augmented EFIE, or fast_entry = 0
            alldat(k) = Zentry_PLATE_g(quant_c, rg(ir), cg(jc))
         endif
      enddo
#ifdef HAVE_OPENMP
      !$omp end parallel do
#endif
      deallocate (lro, lco, voff, rg, cg, re, ce, rcl, ccl)
      if (allocated(Xr)) deallocate (Xr, Rr, Cr, Xc, Rc, Cc)
      if (allocated(Nmr)) deallocate (Nmr)
#ifdef HAVE_OPENMP
      !$omp atomic
#endif
      nentries_c = nentries_c + ntot
#ifdef HAVE_OPENMP
      !$omp atomic
#endif
      ncalls_c = ncalls_c + 1
   end subroutine plate_block_c

   subroutine plate_get_counts_c(nentries, ncalls) bind(C)
      integer(c_int64_t), intent(out) :: nentries, ncalls
      nentries = nentries_c
      ncalls = ncalls_c
   end subroutine plate_get_counts_c

   !**** right-hand side of the unknown g (grid unknown kmap_c(g)): the plane wave tested with the RWG function (as tensor_solve_PLATE)
   subroutine plate_rhs_c(g, value) bind(C)
      integer(c_int), value :: g
      complex(c_double_complex), intent(out) :: value
      integer :: cls, e
      value = 0d0
      call unknown_of_PLATE(kmap_c(g), cls, e)
      if (cls <= 3 .and. e > 0) then
         if (quant_c%pol == 2) then
            call element_Vinc_HH_SURF(quant_c%inc_theta, quant_c%inc_phi, e, value, quant_c%em)
         else
            call element_Vinc_VV_SURF(quant_c%inc_theta, quant_c%inc_phi, e, value, quant_c%em)
         endif
         if (quant_c%aefie == 1) value = value*quant_c%ascale/quant_c%wavenum**2
      endif
   end subroutine plate_rhs_c

   !**** residuals of the rows rows(1:nrows) of the exact matrix for the solution x (all unknowns of the solver, in their own
   ! numbering): res(k) = b(rows(k)) - sum_n Z(rows(k), n) x(n)
   subroutine plate_row_residuals_c(nrows, rows, x, res) bind(C)
      integer(c_int), value :: nrows
      integer(c_int), intent(in) :: rows(*)
      complex(c_double_complex), intent(in) :: x(*)
      complex(c_double_complex), intent(out) :: res(*)
      integer, parameter :: chunk = 32768
      integer(c_int) :: k, n0, nc, one(1), ncs(1), pg(1), pm(3), row(1)
      integer(c_int), allocatable :: cols(:)
      complex(c_double_complex), allocatable :: dat(:)
      integer(kind=8) :: ne0, ncl0
      integer :: i
      ne0 = nentries_c
      ncl0 = ncalls_c
      allocate (cols(chunk), dat(chunk))
      one = 1
      pg = 0
      pm = (/1, 1, myid_c/)
      do k = 1, nrows
         row(1) = rows(k)
         call plate_rhs_c(rows(k), res(k))
         do n0 = 0, nkeep_c - 1, chunk
            nc = min(chunk, nkeep_c - n0)
            do i = 1, nc
               cols(i) = n0 + i
            enddo
            ncs = nc
            call plate_block_c(1, 1, nc, int(nc, c_int64_t), row, cols, dat, one, ncs, pg, 1, pm, c_null_ptr)
            res(k) = res(k) - sum(dat(1:nc)*x(n0 + 1:n0 + nc))
         enddo
      enddo
      deallocate (cols, dat)
      nentries_c = ne0 ! (the counters are those of the construction)
      ncalls_c = ncl0
   end subroutine plate_row_residuals_c

   subroutine plate_finalize_c() bind(C)
      call delete_quant_PLATE(quant_c)
      if (allocated(kmap_c)) deallocate (kmap_c)
   end subroutine plate_finalize_c

end module EMSURF_PLATE_C_BINDINGS

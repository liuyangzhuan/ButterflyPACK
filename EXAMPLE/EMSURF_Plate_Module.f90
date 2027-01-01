! RWG EFIE / MFIE / augmented EFIE on a structured plate: geometry and matrix entries only.
! This is the tensor-free part of EMSURF_Plate_Module_TENSOR.f90 of the chebyshev branch (the routines up to
! Zentry_PLATE_g, copied unchanged), so that the matrix formats of this branch (HODLR, H, H2) are run on exactly
! the matrix of the H-TENSOR (Tucker) forest, including the masks of that driver (quant%mask). The grid unknowns are numbered (class-1)*L*L + i1 + (i2-1)*L, the
! classes 1 to 3 the x, y and diagonal RWG edges of a cell (dummy unknowns with an identity row where the plate
! has no such edge), and with aefie = 1 the classes 4 and 5 the charges of the two triangles of a cell.
module EMSURF_PLATE_MODULE
use z_BPACK_DEFS
use z_MISC_Utilities
use EMSURF_MODULE
#ifdef HAVE_OPENMP
use omp_lib
#endif
implicit none

	!**** quantities related to the geometry, the discretization and the solver
	type quant_PLATE
		real(kind=8):: freq = 10d9 ! frequency (Hz)
		real(kind=8):: wavenum = 0d0, wavelength = 0d0
		real(kind=8):: h = 0.125d-3 ! side of a cell (m)
		integer:: L = 64 ! cells per dimension
		integer:: N = 8 ! sites per dimension of a leaf of the per-dimension cluster trees; L/N must be a power of two
		integer:: split = 1 ! L/N
		integer:: tlev = 0 ! log2(split)
		real(kind=8):: curv = 0d0 ! radius of the circular arc the first direction is bent to (m); 0: flat plate
		integer:: quad = 7 ! Gauss points per triangle (4, 6 or 7)
		real(kind=8):: inc_theta = 0d0, inc_phi = 0d0 ! direction of the incident plane wave (degrees)
		integer:: pol = 1 ! polarization of the incident plane wave: 1: theta (VV), 2: phi (HH)
		integer:: Nunk = 0 ! 3*L*L grid unknowns (RWG functions and dummy sites)
		integer:: Nrwg = 0 ! number of RWG functions
		type(quant_EMSURF), pointer:: em => null() ! the mesh and the RWG data in the layout of EMSURF_Module.f90
		integer, allocatable:: eid(:, :) ! eid(i+(j-1)*L, c): edge of em of site (i,j) of class c, 0 for a dummy site
		complex(kind=8):: dval = 1d0 ! diagonal entry of the dummy sites
		integer:: mask = 0 ! embedding of a structure that covers part of the plate (--mask): 0 the full plate; a periodic array of unit cells of mask_cell x mask_cell cells with metal on 1: a square patch, 2: a cross, 3: a Jerusalem cross, 4: a disc (staircase of cells), 5: these four in turn from unit cell to unit cell, 6 to 9: the complements of 1 to 4 (slots of that shape cut in the plate). The RWG functions with a triangle off the metal and the charges of the triangles off the metal become dummy unknowns (zero rows and columns, the diagonal entry of the dummy sites)
		integer:: mask_cell = 32 ! cells per side of a unit cell of the mask (--mask_cell)
		integer, allocatable:: tmask(:) ! tmask(t): 1 triangle t carries metal, 0 not (all 1 without a mask)
		real(kind=8):: cfie_alpha = 1d0 ! alpha*EFIE + (1-alpha)*eta0*MFIE, as CFIE_alpha of EMSURF_Module.f90: 1 the EFIE (default); 0 the MFIE, a second-kind operator that is not a valid formulation on an open surface (diagnostic only); on a flat plate its n x K part vanishes and the MFIE is half the Gram matrix
		integer:: aefie = 0 ! 1: augmented EFIE (Qian and Chew): the charges of the triangles (one pulse function per triangle) are unknowns besides the RWG currents, as classes 4 (lower-left triangle of a cell) and 5 (upper-right triangle), see aefie_entry_PLATE
		integer:: ncls = 3 ! classes of grid unknowns: 3 (x, y, d edges), or 5 with aefie = 1
		real(kind=8):: asig = 1d0, atau = 1d0 ! augmented EFIE: scaling of the charge unknowns (sigma) and of the continuity equations (tau), set by geo_modeling_PLATE so that the four kinds of blocks have entries of the same size on one cell
		real(kind=8):: ascale = 1d0 ! augmented EFIE: factor on all entries and on the right-hand side, 1/|X_ee|, so that the entries are O(1)
		integer:: fast_entry = 1 ! 1: entries from the quadrature points of the two edges, whole subtensors at a time; 0: Zelem_EMSURF entry by entry
		integer:: npt = 14 ! quadrature points of an RWG function (two triangles)
		integer(kind=8):: nentries = 0, ncalls = 0 ! entries and subtensor lists requested through Zelem_tensor_PLATE_block (diagnostic)
		real(kind=8):: tblock = 0d0 ! wall time in Zelem_tensor_PLATE_block (diagnostic)
	end type quant_PLATE

contains

	!**** point of the plate at the lattice coordinates (a,b), in cells, 0 <= a,b <= L
	subroutine plate_point(quant, a, b, r)
		implicit none
		type(quant_PLATE):: quant
		real(kind=8) a, b, r(3), s, t
		s = (a - quant%L/2d0)*quant%h
		t = (b - quant%L/2d0)*quant%h
		if (quant%curv > 0d0) then
			r = (/quant%curv*sin(s/quant%curv), t, quant%curv*(1d0 - cos(s/quant%curv))/)
		else
			r = (/s, t, 0d0/)
		endif
	end subroutine plate_point

	!**** the structured mesh and the RWG functions in the layout of EMSURF_Module.f90, and the edge of every site
	subroutine geo_modeling_PLATE(quant, ptree)
		implicit none
		type(quant_PLATE), target:: quant
		type(z_proctree):: ptree
		type(quant_EMSURF), pointer:: em
		class(*), pointer:: qp
		integer L, i, j, a, b, e, c, t1, t2, k, ic, pat, nmc, nme
		real(kind=8) v1(3), v2(3), v3(3), le, ux, uy
		logical metal
		complex(kind=8) zv, zs

		L = quant%L
		quant%wavelength = BPACK_cd/quant%freq
		quant%wavenum = 2d0*BPACK_pi/quant%wavelength
		quant%split = L/quant%N
		call z_assert(quant%split*quant%N == L .and. iand(quant%split, quant%split - 1) == 0, 'L/leaf must be a power of two')
		quant%tlev = 0
		do while (2**quant%tlev < quant%split)
			quant%tlev = quant%tlev + 1
		enddo
		call z_assert(quant%aefie == 0 .or. (quant%aefie == 1 .and. quant%cfie_alpha == 1d0), 'the augmented EFIE needs cfie_alpha = 1')
		quant%ncls = 3 + 2*quant%aefie
		quant%Nunk = quant%ncls*L*L
		quant%Nrwg = 3*L*L - 2*L

		allocate (quant%em)
		em => quant%em
		em%freq = quant%freq
		em%wavelength = quant%wavelength
		em%wavenum = quant%wavenum
		em%CFIE_alpha = quant%cfie_alpha
		em%integral_points = quant%quad
		em%scaling = 1d0
		em%mesh_normal = 1
		em%maxnode = (L + 1)**2
		em%maxpatch = 2*L*L
		em%maxedge = quant%Nrwg
		em%Nunk = quant%Nrwg
		allocate (em%ng1(em%integral_points), em%ng2(em%integral_points), em%ng3(em%integral_points), em%gauss_w(em%integral_points))
		call gauss_points(em)
		allocate (em%xyz(3, em%maxnode + em%maxedge), em%node_of_patch(0:3, em%maxpatch), em%normal_of_patch(3, em%maxpatch))
		allocate (em%info_unk(0:6, em%maxedge), quant%eid(L*L, 3))
		! nodes (a,b), a,b = 0..L
		do b = 0, L
			do a = 0, L
				call plate_point(quant, dble(a), dble(b), em%xyz(:, nd(a, b)))
			enddo
		enddo
		! triangles of cell (i,j): the lower-left one 2*ic-1 and the upper-right one 2*ic, both counterclockwise
		do j = 1, L
			do i = 1, L
				ic = i + (j - 1)*L
				em%node_of_patch(0, 2*ic - 1) = 3
				em%node_of_patch(1:3, 2*ic - 1) = (/nd(i - 1, j - 1), nd(i, j - 1), nd(i - 1, j)/)
				em%node_of_patch(0, 2*ic) = 3
				em%node_of_patch(1:3, 2*ic) = (/nd(i, j - 1), nd(i, j), nd(i - 1, j)/)
			enddo
		enddo
		do k = 1, em%maxpatch
			v1 = em%xyz(:, em%node_of_patch(2, k)) - em%xyz(:, em%node_of_patch(1, k))
			v2 = em%xyz(:, em%node_of_patch(3, k)) - em%xyz(:, em%node_of_patch(1, k))
			call z_rrcurl(v1, v2, v3)
			em%normal_of_patch(:, k) = v3/sqrt(sum(v3**2))
		enddo
		! RWG functions: info_unk(1:2) the nodes of the edge, (3:4) the two triangles, (5:6) their free vertices
		quant%eid = 0
		e = 0
		do c = 1, 3
			do j = 1, L
				do i = 1, L
					ic = i + (j - 1)*L
					if (c == 1) then ! top edge of the cell
						if (j == L) cycle
						e = e + 1
						em%info_unk(1:6, e) = (/nd(i - 1, j), nd(i, j), 2*ic, 2*(ic + L) - 1, nd(i, j - 1), nd(i - 1, j + 1)/)
					else if (c == 2) then ! right edge of the cell
						if (i == L) cycle
						e = e + 1
						em%info_unk(1:6, e) = (/nd(i, j - 1), nd(i, j), 2*ic, 2*(ic + 1) - 1, nd(i - 1, j), nd(i + 1, j - 1)/)
					else ! diagonal of the cell
						e = e + 1
						em%info_unk(1:6, e) = (/nd(i, j - 1), nd(i - 1, j), 2*ic - 1, 2*ic, nd(i - 1, j - 1), nd(i, j)/)
					endif
					quant%eid(ic, c) = e
					em%info_unk(0, e) = em%maxnode + e
					em%xyz(:, em%maxnode + e) = (em%xyz(:, em%info_unk(1, e)) + em%xyz(:, em%info_unk(2, e)))/2d0
				enddo
			enddo
		enddo
		call z_assert(e == quant%Nrwg, 'wrong number of RWG functions')
		em%minedgelength = quant%h
		em%maxedgelength = quant%h*sqrt(2d0)
		! the dummy sites take the self term of a diagonal edge in the middle of the plate
		quant%npt = 2*em%integral_points
		qp => quant%em
		e = quant%eid(L/2 + (L/2 - 1)*L, 3)
		call Zelem_EMSURF(e, e, quant%dval, qp)
		if (quant%aefie == 1) then
			! the dummy sites take the vector-potential self term X_ee; sigma and tau make the coupling of the edge e to its first
			! triangle, sigma*(D^T P)_et, and the continuity entry tau*D_te as large as X_ee
			call Zelem_parts_PLATE(quant, e, e, zv, zs)
			quant%dval = zv
			le = sqrt(sum((em%xyz(:, em%info_unk(1, e)) - em%xyz(:, em%info_unk(2, e)))**2))
			quant%asig = abs(zv)/abs(Zet_exact_PLATE(quant, e, em%info_unk(3, e)))
			quant%atau = abs(zv)/le
			quant%ascale = 1d0/abs(zv)
		endif
		if (quant%fast_entry == 1) call fast_entry_test_PLATE(quant, ptree)
		! the mask: the triangles of the cells off the metal, and the RWG functions that lose a triangle
		allocate (quant%tmask(em%maxpatch))
		quant%tmask = 1
		nmc = L*L
		nme = quant%Nrwg
		if (quant%mask > 0) then
			call z_assert(quant%mask <= 9 .and. quant%mask_cell >= 2 .and. mod(L, quant%mask_cell) == 0, 'mask: pattern 1 to 9, and the unit cell must divide L')
			nmc = 0
			do j = 1, L
				do i = 1, L
					ic = i + (j - 1)*L
					pat = quant%mask
					if (pat > 5) pat = pat - 5 ! patterns 6 to 9: the complements of 1 to 4 (slots of that shape in the plate)
					if (pat == 5) pat = 1 + mod((i - 1)/quant%mask_cell + 2*((j - 1)/quant%mask_cell), 4)
					ux = abs((mod(i - 1, quant%mask_cell) + 0.5d0)/quant%mask_cell - 0.5d0)
					uy = abs((mod(j - 1, quant%mask_cell) + 0.5d0)/quant%mask_cell - 0.5d0)
					metal = .false.
					select case (pat)
					case (1) ! square patch, 80 % of the unit cell per side
						metal = ux < 0.4d0 .and. uy < 0.4d0
					case (2) ! cross: two bars, 80 % long and 20 % wide
						metal = (ux < 0.1d0 .and. uy < 0.4d0) .or. (uy < 0.1d0 .and. ux < 0.4d0)
					case (3) ! Jerusalem cross: two bars, 12.5 % wide, with a cap across every end
						metal = (ux < 0.0625d0 .and. uy < 0.4d0) .or. (uy < 0.0625d0 .and. ux < 0.4d0) &
							.or. (ux >= 0.3d0 .and. ux < 0.4d0 .and. uy < 0.22d0) .or. (uy >= 0.3d0 .and. uy < 0.4d0 .and. ux < 0.22d0)
					case (4) ! disc of diameter 80 % of the unit cell
						metal = ux**2 + uy**2 < 0.16d0
					end select
					if (quant%mask > 5) metal = .not. metal
					if (metal) then
						nmc = nmc + 1
					else
						quant%tmask(2*ic - 1:2*ic) = 0
					endif
				enddo
			enddo
			nme = 0
			do c = 1, 3
				do ic = 1, L*L
					e = quant%eid(ic, c)
					if (e == 0) cycle
					if (quant%tmask(em%info_unk(3, e)) == 0 .or. quant%tmask(em%info_unk(4, e)) == 0) then
						quant%eid(ic, c) = 0
					else
						nme = nme + 1
					endif
				enddo
			enddo
		endif

		if (ptree%MyID == Main_ID) then
			write (*, *) ''
			write (*, '(A,I7,A,I7,A,Es12.4,A)') ' structured plate:', L, ' x', L, ' cells of side', quant%h, ' m'
			write (*, '(A,F10.4,A,F10.2)') ' plate side / wavelength:', L*quant%h/quant%wavelength, '   wavelength / cell side:', quant%wavelength/quant%h
			if (quant%curv > 0d0) write (*, '(A,Es12.4,A,F8.2,A)') ' bent to an arc of radius', quant%curv, ' m (', L*quant%h/quant%curv*180d0/BPACK_pi, ' degrees)'
			if (quant%aefie == 1) then
				write (*, '(A)') ' formulation: augmented EFIE (RWG currents and triangle charges, 5 classes)'
				write (*, '(A,2Es12.4,A,Es12.4)') ' augmented EFIE: dummy diagonal X_ee', quant%dval, '; sigma', quant%asig
				write (*, '(A,Es12.4,A,Es12.4,A,Es12.4)') ' augmented EFIE: tau', quant%atau, '; charge block -tau*sigma*k^2', quant%atau*quant%asig*quant%wavenum**2, &
					'; all entries and the right-hand side times', quant%ascale
			else if (quant%cfie_alpha == 1d0) then
				write (*, '(A)') ' formulation: EFIE'
			else if (quant%cfie_alpha == 0d0) then
				write (*, '(A)') ' formulation: MFIE (second kind; not a valid formulation on an open surface, diagnostic only)'
			else
				write (*, '(A,F6.3,A)') ' formulation: CFIE, ', quant%cfie_alpha, ' EFIE + (1 - alpha) eta0 MFIE'
			endif
			write (*, '(A,I10,A,I1,A,I10)') ' RWG functions:', quant%Nrwg, '   grid unknowns (', quant%ncls, ' classes):', quant%Nunk
			if (quant%mask > 0) write (*, '(A,I2,A,I5,A,I10,A,I10,A,F6.2,A,I10,A,I10,A,I10)') ' mask: pattern', quant%mask, ', unit cells of', quant%mask_cell, ' cells per side; cells with metal', nmc, ' of', L*L, ' (', 100d0*nmc/(dble(L)*L), ' %); RWG functions on the metal', nme, ' of', quant%Nrwg, '; unknowns of the structure', nme + merge(2*nmc, 0, quant%aefie == 1)
			write (*, *) ''
		endif
	contains
		integer function nd(a, b)
			integer a, b
			nd = a + b*(L + 1) + 1
		end function nd
	end subroutine geo_modeling_PLATE

	subroutine delete_quant_PLATE(quant)
		implicit none
		type(quant_PLATE):: quant
		if (associated(quant%em)) then
			if (allocated(quant%em%ng1)) deallocate (quant%em%ng1, quant%em%ng2, quant%em%ng3, quant%em%gauss_w)
			if (allocated(quant%em%xyz)) deallocate (quant%em%xyz)
			if (allocated(quant%em%node_of_patch)) deallocate (quant%em%node_of_patch)
			if (allocated(quant%em%normal_of_patch)) deallocate (quant%em%normal_of_patch)
			if (allocated(quant%em%info_unk)) deallocate (quant%em%info_unk)
			deallocate (quant%em)
		endif
		if (allocated(quant%eid)) deallocate (quant%eid)
		if (allocated(quant%tmask)) deallocate (quant%tmask)
	end subroutine delete_quant_PLATE

	!**** entry between site (m1,m2) of class p and site (n1,n2) of class q
	complex(kind=8) function Zentry_PLATE(quant, p, m1, m2, q, n1, n2)
		implicit none
		type(quant_PLATE):: quant
		integer p, m1, m2, q, n1, n2, em, en
		class(*), pointer:: qp
		if (quant%aefie == 1) then
			Zentry_PLATE = aefie_entry_PLATE(quant, p, m1 + (m2 - 1)*quant%L, q, n1 + (n2 - 1)*quant%L)
			return
		endif
		em = quant%eid(m1 + (m2 - 1)*quant%L, p)
		en = quant%eid(n1 + (n2 - 1)*quant%L, q)
		if (em == 0 .or. en == 0) then
			Zentry_PLATE = 0d0
			if (p == q .and. m1 == n1 .and. m2 == n2) Zentry_PLATE = quant%dval
		else if (quant%fast_entry == 1) then
			Zentry_PLATE = Zedge_fast_PLATE(quant, em, en)
		else
			qp => quant%em
			call Zelem_EMSURF(em, en, Zentry_PLATE, qp)
		endif
	end function Zentry_PLATE

	!**** quadrature points of the RWG function of edge e (0: a dummy site, all weights zero): positions X, and the weights
	! C = sign*w*length and RHO = C*(x - free vertex) of the scalar and the vector part, for the two triangles one after another;
	! NR (optional): the unit normal of the triangle of every point
	subroutine edge_points_PLATE(quant, e, X, RHO, C, NR)
		implicit none
		type(quant_PLATE):: quant
		integer e, jj, i, k, t
		real(kind=8) X(3, *), RHO(3, *), C(*), le, sgn, w
		real(kind=8), optional:: NR(3, *)
		type(quant_EMSURF), pointer:: em
		em => quant%em
		if (e == 0) then
			X(:, 1:quant%npt) = 0d0
			RHO(:, 1:quant%npt) = 0d0
			C(1:quant%npt) = 0d0
			if (present(NR)) NR(:, 1:quant%npt) = 0d0
			return
		endif
		le = sqrt(sum((em%xyz(:, em%info_unk(1, e)) - em%xyz(:, em%info_unk(2, e)))**2))
		k = 0
		do jj = 3, 4
			t = em%info_unk(jj, e)
			sgn = 1d0
			if (jj == 4) sgn = -1d0
			do i = 1, em%integral_points
				k = k + 1
				X(:, k) = em%ng1(i)*em%xyz(:, em%node_of_patch(1, t)) + em%ng2(i)*em%xyz(:, em%node_of_patch(2, t)) + em%ng3(i)*em%xyz(:, em%node_of_patch(3, t))
				w = sgn*em%gauss_w(i)*le
				C(k) = w
				RHO(:, k) = w*(X(:, k) - em%xyz(:, em%info_unk(jj + 2, e)))
				if (present(NR)) NR(:, k) = em%normal_of_patch(:, t)
			enddo
		enddo
	end subroutine edge_points_PLATE

	!**** .true. if the edges em and en share a triangle (the entry then has singular triangle pairs)
	logical function edges_touch_PLATE(quant, em, en)
		implicit none
		type(quant_PLATE):: quant
		integer em, en
		associate (iu => quant%em%info_unk)
			edges_touch_PLATE = iu(3, em) == iu(3, en) .or. iu(3, em) == iu(4, en) .or. iu(4, em) == iu(3, en) .or. iu(4, em) == iu(4, en)
		end associate
	end function edges_touch_PLATE

	!**** entry from the quadrature points of the two RWG functions, alpha*EFIE + (1-alpha)*eta0*MFIE as in Zelem_EMSURF
	! without singular triangle pairs.
	! EFIE: (j/(8 pi^2 f eps0)) * sum_ab exp(-jkR_ab)/R_ab * (k^2 RHO_a.RHO_b - 4 C_a C_b).
	! MFIE: -sum_ab (n_a x (RHO_b x g_ab)).RHO_a = -sum_ab [(RHO_a.RHO_b)(n_a.d) - (RHO_a.d)(n_a.RHO_b)] (1+jkR) exp(-jkR)/(4 pi R^3),
	! with d = Xm_a - Xn_b, R = |d|, g_ab = d (1+jkR) exp(-jkR)/(4 pi R^3), and Nm the normals of the test points (unused if alpha = 1).
	complex(kind=8) function Zpoints_PLATE(np, wavenum, cst, Xm, Rm, Cm, Xn, Rn, Cn, alpha, Nm)
		implicit none
		integer np, a, b
		real(kind=8) wavenum, alpha, Xm(3, np), Rm(3, np), Cm(np), Xn(3, np), Rn(3, np), Cn(np), Nm(3, np)
		complex(kind=8) cst
		real(kind=8) re, im, k2, kd, d(np), t(np)
		Zpoints_PLATE = 0d0
		if (alpha /= 0d0) then
			k2 = wavenum**2
			re = 0d0
			im = 0d0
			do a = 1, np
				!$omp simd
				do b = 1, np
					d(b) = sqrt((Xm(1, a) - Xn(1, b))**2 + (Xm(2, a) - Xn(2, b))**2 + (Xm(3, a) - Xn(3, b))**2)
					t(b) = (k2*(Rm(1, a)*Rn(1, b) + Rm(2, a)*Rn(2, b) + Rm(3, a)*Rn(3, b)) - 4d0*Cm(a)*Cn(b))/d(b)
				enddo
				do b = 1, np
					re = re + t(b)*cos(wavenum*d(b))
					im = im - t(b)*sin(wavenum*d(b))
				enddo
			enddo
			Zpoints_PLATE = alpha*cst*cmplx(re, im, kind=8)
		endif
		if (alpha /= 1d0) then
			re = 0d0
			im = 0d0
			do a = 1, np
				!$omp simd
				do b = 1, np
					d(b) = sqrt((Xm(1, a) - Xn(1, b))**2 + (Xm(2, a) - Xn(2, b))**2 + (Xm(3, a) - Xn(3, b))**2)
					t(b) = ((Rm(1, a)*Rn(1, b) + Rm(2, a)*Rn(2, b) + Rm(3, a)*Rn(3, b)) &
						*(Nm(1, a)*(Xm(1, a) - Xn(1, b)) + Nm(2, a)*(Xm(2, a) - Xn(2, b)) + Nm(3, a)*(Xm(3, a) - Xn(3, b))) &
						- (Rm(1, a)*(Xm(1, a) - Xn(1, b)) + Rm(2, a)*(Xm(2, a) - Xn(2, b)) + Rm(3, a)*(Xm(3, a) - Xn(3, b))) &
						*(Nm(1, a)*Rn(1, b) + Nm(2, a)*Rn(2, b) + Nm(3, a)*Rn(3, b)))/(4d0*BPACK_pi*d(b)**3)
				enddo
				do b = 1, np
					kd = wavenum*d(b)
					re = re + t(b)*(cos(kd) + kd*sin(kd))
					im = im + t(b)*(kd*cos(kd) - sin(kd))
				enddo
			enddo
			Zpoints_PLATE = Zpoints_PLATE - (1d0 - alpha)*BPACK_impedence0*cmplx(re, im, kind=8)
		endif
	end function Zpoints_PLATE

	!**** entry of Zelem_EMSURF between the edges em and en
	complex(kind=8) function Zedge_emsurf_PLATE(quant, em, en)
		implicit none
		type(quant_PLATE):: quant
		integer em, en
		class(*), pointer:: qp
		qp => quant%em
		call Zelem_EMSURF(em, en, Zedge_emsurf_PLATE, qp)
	end function Zedge_emsurf_PLATE

	!**** entry between the edges em and en (both > 0): Zelem_EMSURF if they share a triangle, the point sums otherwise
	complex(kind=8) function Zedge_fast_PLATE(quant, em, en)
		implicit none
		type(quant_PLATE):: quant
		integer em, en
		class(*), pointer:: qp
		real(kind=8) Xm(3, quant%npt), Rm(3, quant%npt), Cm(quant%npt), Nm(3, quant%npt), Xn(3, quant%npt), Rn(3, quant%npt), Cn(quant%npt)
		if (edges_touch_PLATE(quant, em, en)) then
			qp => quant%em
			call Zelem_EMSURF(em, en, Zedge_fast_PLATE, qp)
		else
			call edge_points_PLATE(quant, em, Xm, Rm, Cm, Nm)
			call edge_points_PLATE(quant, en, Xn, Rn, Cn)
			Zedge_fast_PLATE = Zpoints_PLATE(quant%npt, quant%wavenum, BPACK_junit/(8d0*BPACK_pi**2*quant%freq*BPACK_eps0), Xm, Rm, Cm, Xn, Rn, Cn, &
				quant%cfie_alpha, Nm)
		endif
	end function Zedge_fast_PLATE

	!******** augmented EFIE (quant%aefie = 1)
	! With D_tn = s_nt l_n (s_nt = +1 on the first triangle info_unk(3,n) of the edge n, -1 on the second, 0 elsewhere) and the
	! triangle-pair matrix P of Ptri_PLATE, the EFIE entry of Zelem_EMSURF splits exactly as Z = k^2 X + D^T P D: X (Zelem_parts_PLATE)
	! is the vector-potential part without its factor k^2, D^T P D the scalar-potential part. The charges rho = D I/(sigma k^2) become
	! unknowns and the system is
	!    [ X          sigma D^T P      ] [ I   ]   [ b/k^2 ]
	!    [ tau D     -tau sigma k^2 I  ] [ rho ] = [ 0     ],
	! whose Schur complement on the currents is X + D^T P D/k^2 = Z/k^2. No factor 1/k is left, so the loop and the charge parts of
	! a block are no longer added with weights k a and 1/(k a). Classes 4 and 5 hold the triangles 2ic-1 and 2ic of the cell ic.

	!**** triangle of the site ic of class c (4 or 5)
	integer function tri_of_PLATE(ic, c)
		implicit none
		integer ic, c
		tri_of_PLATE = 2*ic - 1 + (c - 4)
	end function tri_of_PLATE

	!**** quadrature points X and weights W (those of gau_grobal) of the triangle t
	subroutine tri_points_PLATE(quant, t, X, W)
		implicit none
		type(quant_PLATE):: quant
		integer t, i
		real(kind=8) X(3, *), W(*)
		associate (em => quant%em)
			do i = 1, em%integral_points
				X(:, i) = em%ng1(i)*em%xyz(:, em%node_of_patch(1, t)) + em%ng2(i)*em%xyz(:, em%node_of_patch(2, t)) + em%ng3(i)*em%xyz(:, em%node_of_patch(3, t))
				W(i) = em%gauss_w(i)
			enddo
		end associate
	end subroutine tri_points_PLATE

	!**** scalar potential between the pulse functions of the triangles t1 (test) and t2 (source), with the quadrature and the
	! self-triangle treatment of the scalar part of Zelem_EMSURF: that part of the entry between the edges m and n is
	! sum_{t1 in m, t2 in n} s_m,t1 l_m s_n,t2 l_n Ptri_PLATE(t1, t2)
	complex(kind=8) function Ptri_PLATE(quant, t1, t2)
		implicit none
		type(quant_PLATE):: quant
		integer t1, t2, i, j, e, jj, nq
		real(kind=8) Xm(3, quant%em%integral_points), Wm(quant%em%integral_points), Xn(3, quant%em%integral_points), Wn(quant%em%integral_points), d, k
		complex(kind=8) imp, acc
		nq = quant%em%integral_points
		k = quant%wavenum
		call tri_points_PLATE(quant, t1, Xm, Wm)
		call tri_points_PLATE(quant, t2, Xn, Wn)
		e = quant%eid((t2 + 1)/2, 3) ! the diagonal of the cell of t2 has t2 as its triangle jj
		jj = 4 - mod(t2, 2)
		acc = 0d0
		do i = 1, nq
			imp = 0d0
			do j = 1, nq
				d = sqrt(sum((Xm(:, i) - Xn(:, j))**2))
				if (t1 == t2 .and. d == 0d0) then
					imp = imp + Wn(j)*(-BPACK_junit*k) + ianalytic(e, jj, Xn(1, j), Xn(2, j), Xn(3, j), quant%em)
				else if (t1 == t2) then
					! self triangle: ianalytic is the whole static integral of 1/R, so the other points add the smooth remainder only
					imp = imp + Wn(j)*(exp(-BPACK_junit*k*d) - 1d0)/d
				else
					imp = imp + Wn(j)*exp(-BPACK_junit*k*d)/d
				endif
			enddo
			acc = acc + Wm(i)*imp
		enddo
		Ptri_PLATE = -4d0*BPACK_junit/(8d0*BPACK_pi**2*quant%freq*BPACK_eps0)*acc
	end function Ptri_PLATE

	!**** the two parts of the EFIE entry of Zelem_EMSURF between the edges m and n, with its quadrature and singular terms:
	! Zelem_EMSURF = k^2 zv + zs, zv the vector-potential part without k^2 (X_mn), zs the scalar-potential part ((D^T P D)_mn)
	subroutine Zelem_parts_PLATE(quant, m, n, zv, zs)
		implicit none
		type(quant_PLATE):: quant
		integer m, n, i, j, ii, jj, t1, t2, nq, nodn
		real(kind=8) Xm(3, quant%em%integral_points), Wm(quant%em%integral_points), Xn(3, quant%em%integral_points), Wn(quant%em%integral_points)
		real(kind=8) am(3), lm, ln, d, k
		complex(kind=8) zv, zs, aa(3), bb, imp, imp1, imp2, imp3, g, ctemp1, ctemp2, cst
		nq = quant%em%integral_points
		k = quant%wavenum
		cst = BPACK_junit/(8d0*BPACK_pi**2*quant%freq*BPACK_eps0)
		associate (em => quant%em)
			lm = sqrt(sum((em%xyz(:, em%info_unk(1, m)) - em%xyz(:, em%info_unk(2, m)))**2))
			ln = sqrt(sum((em%xyz(:, em%info_unk(1, n)) - em%xyz(:, em%info_unk(2, n)))**2))
			ctemp1 = 0d0
			ctemp2 = 0d0
			do ii = 3, 4
				t1 = em%info_unk(ii, m)
				call tri_points_PLATE(quant, t1, Xm, Wm)
				do i = 1, nq
					am = Xm(:, i) - em%xyz(:, em%info_unk(ii + 2, m))
					aa = 0d0
					bb = 0d0
					do jj = 3, 4
						t2 = em%info_unk(jj, n)
						call tri_points_PLATE(quant, t2, Xn, Wn)
						imp = 0d0
						imp1 = 0d0
						imp2 = 0d0
						do j = 1, nq
							d = sqrt(sum((Xm(:, i) - Xn(:, j))**2))
							if (t1 == t2 .and. d == 0d0) then
								imp = imp + Wn(j)*(-BPACK_junit*k)
								imp1 = imp1 + em%ng1(j)*Wn(j)*(-BPACK_junit*k)
								imp2 = imp2 + em%ng2(j)*Wn(j)*(-BPACK_junit*k)
								imp = imp + ianalytic(n, jj, Xn(1, j), Xn(2, j), Xn(3, j), em)
								imp1 = imp1 + ianalytic2(n, jj, Xn(1, j), Xn(2, j), Xn(3, j), 1, em)
								imp2 = imp2 + ianalytic2(n, jj, Xn(1, j), Xn(2, j), Xn(3, j), 2, em)
							else
								! self triangle: ianalytic and ianalytic2 are the whole static integrals, so the other points add the
								! smooth remainder (exp(-jkd) - 1)/d only
								if (t1 == t2) then
									g = (exp(-BPACK_junit*k*d) - 1d0)/d
								else
									g = exp(-BPACK_junit*k*d)/d
								endif
								imp = imp + Wn(j)*g
								imp1 = imp1 + em%ng1(j)*Wn(j)*g
								imp2 = imp2 + em%ng2(j)*Wn(j)*g
							endif
						enddo
						imp3 = imp - imp1 - imp2
						nodn = em%info_unk(jj + 2, n)
						aa = aa + (-1)**(jj + 1)*(em%xyz(:, em%node_of_patch(1, t2))*imp1 + em%xyz(:, em%node_of_patch(2, t2))*imp2 &
							+ em%xyz(:, em%node_of_patch(3, t2))*imp3 - em%xyz(:, nodn)*imp)
						bb = bb + (-1)**(jj + 1)*imp
					enddo
					ctemp1 = ctemp1 + (-1)**(ii + 1)*sum(aa*am)*Wm(i)
					ctemp2 = ctemp2 + 4d0*(-1)**(ii + 1)*bb*Wm(i)
				enddo
			enddo
		end associate
		zv = lm*ln*cst*ctemp1
		zs = -lm*ln*cst*ctemp2
	end subroutine Zelem_parts_PLATE

	!**** (D^T P)_mt between the edge m and the triangle t, with the self-triangle terms when t is a triangle of m
	complex(kind=8) function Zet_exact_PLATE(quant, m, t)
		implicit none
		type(quant_PLATE):: quant
		integer m, t
		real(kind=8) lm
		associate (em => quant%em)
			lm = sqrt(sum((em%xyz(:, em%info_unk(1, m)) - em%xyz(:, em%info_unk(2, m)))**2))
			Zet_exact_PLATE = lm*(Ptri_PLATE(quant, em%info_unk(3, m), t) - Ptri_PLATE(quant, em%info_unk(4, m), t))
		end associate
	end function Zet_exact_PLATE

	!**** X_mn from the quadrature points of two RWG functions that share no triangle: cst*sum_ab exp(-jkR_ab)/R_ab RHO_a.RHO_b
	complex(kind=8) function Zpoints_vec_PLATE(np, wavenum, cst, Xm, Rm, Xn, Rn)
		implicit none
		integer np, a, b
		real(kind=8) wavenum, Xm(3, np), Rm(3, np), Xn(3, np), Rn(3, np), re, im, d(np), t(np)
		complex(kind=8) cst
		re = 0d0
		im = 0d0
		do a = 1, np
			!$omp simd
			do b = 1, np
				d(b) = sqrt((Xm(1, a) - Xn(1, b))**2 + (Xm(2, a) - Xn(2, b))**2 + (Xm(3, a) - Xn(3, b))**2)
				t(b) = (Rm(1, a)*Rn(1, b) + Rm(2, a)*Rn(2, b) + Rm(3, a)*Rn(3, b))/d(b)
			enddo
			do b = 1, np
				re = re + t(b)*cos(wavenum*d(b))
				im = im - t(b)*sin(wavenum*d(b))
			enddo
		enddo
		Zpoints_vec_PLATE = cst*cmplx(re, im, kind=8)
	end function Zpoints_vec_PLATE

	!**** (D^T P)_mt from the npm quadrature points of the edge m (weights C of edge_points_PLATE) and the nq points of the
	! triangle t (weights W of tri_points_PLATE), when t is not a triangle of m: -4 cst sum_ab C_a W_b exp(-jkR_ab)/R_ab
	complex(kind=8) function Zpoints_et_PLATE(npm, nq, wavenum, cst, Xm, Cm, Xt, Wt)
		implicit none
		integer npm, nq, a, b
		real(kind=8) wavenum, Xm(3, npm), Cm(npm), Xt(3, nq), Wt(nq), re, im, d(nq), t(nq)
		complex(kind=8) cst
		re = 0d0
		im = 0d0
		do a = 1, npm
			!$omp simd
			do b = 1, nq
				d(b) = sqrt((Xm(1, a) - Xt(1, b))**2 + (Xm(2, a) - Xt(2, b))**2 + (Xm(3, a) - Xt(3, b))**2)
				t(b) = Cm(a)*Wt(b)/d(b)
			enddo
			do b = 1, nq
				re = re + t(b)*cos(wavenum*d(b))
				im = im - t(b)*sin(wavenum*d(b))
			enddo
		enddo
		Zpoints_et_PLATE = -4d0*cst*cmplx(re, im, kind=8)
	end function Zpoints_et_PLATE

	!**** entry of the augmented EFIE between the site im of class p and the site in of class q (sites i1+(i2-1)*L)
	complex(kind=8) function aefie_entry_PLATE(quant, p, im, q, in)
		implicit none
		type(quant_PLATE):: quant
		integer p, im, q, in, em, en, t, t2
		real(kind=8) Xm(3, quant%npt), Rm(3, quant%npt), Cm(quant%npt), Xn(3, quant%npt), Rn(3, quant%npt), Cn(quant%npt), ln
		complex(kind=8) zv, zs, cst
		cst = BPACK_junit/(8d0*BPACK_pi**2*quant%freq*BPACK_eps0)
		aefie_entry_PLATE = 0d0
		if (p <= 3 .and. q <= 3) then ! X
			em = quant%eid(im, p)
			en = quant%eid(in, q)
			if (em == 0 .or. en == 0) then
				if (p == q .and. im == in .and. em == 0 .and. en == 0) aefie_entry_PLATE = quant%dval
			else if (edges_touch_PLATE(quant, em, en) .or. quant%fast_entry /= 1) then
				call Zelem_parts_PLATE(quant, em, en, zv, zs)
				aefie_entry_PLATE = zv
			else
				call edge_points_PLATE(quant, em, Xm, Rm, Cm)
				call edge_points_PLATE(quant, en, Xn, Rn, Cn)
				aefie_entry_PLATE = Zpoints_vec_PLATE(quant%npt, quant%wavenum, cst, Xm, Rm, Xn, Rn)
			endif
		else if (p <= 3) then ! sigma D^T P
			em = quant%eid(im, p)
			t = tri_of_PLATE(in, q)
			if (em == 0) return
			if (quant%tmask(t) == 0) return
			if (t == quant%em%info_unk(3, em) .or. t == quant%em%info_unk(4, em) .or. quant%fast_entry /= 1) then
				aefie_entry_PLATE = quant%asig*Zet_exact_PLATE(quant, em, t)
			else
				call edge_points_PLATE(quant, em, Xm, Rm, Cm)
				call tri_points_PLATE(quant, t, Xn, Cn)
				aefie_entry_PLATE = quant%asig*Zpoints_et_PLATE(quant%npt, quant%em%integral_points, quant%wavenum, cst, Xm, Cm, Xn, Cn)
			endif
		else if (q <= 3) then ! tau D
			t = tri_of_PLATE(im, p)
			en = quant%eid(in, q)
			if (en == 0) return
			associate (iu => quant%em%info_unk, xyz => quant%em%xyz)
				ln = sqrt(sum((xyz(:, iu(1, en)) - xyz(:, iu(2, en)))**2))
				if (t == iu(3, en)) aefie_entry_PLATE = quant%atau*ln
				if (t == iu(4, en)) aefie_entry_PLATE = -quant%atau*ln
			end associate
		else ! -tau sigma k^2 I
			t = tri_of_PLATE(im, p)
			t2 = tri_of_PLATE(in, q)
			if (t == t2) aefie_entry_PLATE = -quant%atau*quant%asig*quant%wavenum**2
		endif
		aefie_entry_PLATE = aefie_entry_PLATE*quant%ascale
	end function aefie_entry_PLATE

	!**** the fast entries against Zelem_EMSURF on a sample of pairs of edges at all distances, and their costs
	subroutine fast_entry_test_PLATE(quant, ptree)
		implicit none
		type(quant_PLATE):: quant
		type(z_proctree):: ptree
		class(*), pointer:: qp
		integer ns, k, em, en, d
		real(kind=8) err, t0, t1, t2, r(2), dmax, vmax
		complex(kind=8) v1, v2, acc
		integer, allocatable:: pm(:), pn(:)
		if (ptree%MyID /= Main_ID) return
		qp => quant%em
		ns = 4000
		allocate (pm(ns), pn(ns))
		do k = 1, ns
			call random_number(r)
			pm(k) = min(quant%Nrwg, 1 + int(r(1)*quant%Nrwg))
			if (mod(k, 2) == 0) then ! a nearby edge
				d = int((r(2) - 0.5d0)*8*quant%L)
				pn(k) = max(1, min(quant%Nrwg, pm(k) + d))
			else
				pn(k) = min(quant%Nrwg, 1 + int(r(2)*quant%Nrwg))
			endif
		enddo
		err = 0d0
		dmax = 0d0
		vmax = 0d0
		acc = 0d0
		t0 = MPI_Wtime()
		do k = 1, ns
			call Zelem_EMSURF(pm(k), pn(k), v1, qp)
			acc = acc + v1
		enddo
		t1 = MPI_Wtime()
		do k = 1, ns
			acc = acc + Zedge_fast_PLATE(quant, pm(k), pn(k))
		enddo
		t2 = MPI_Wtime()
		do k = 1, ns
			call Zelem_EMSURF(pm(k), pn(k), v1, qp)
			v2 = Zedge_fast_PLATE(quant, pm(k), pn(k))
			if (abs(v1) > 0d0) err = max(err, abs(v1 - v2)/abs(v1)) ! MFIE entries between coplanar triangles are exactly 0
			dmax = max(dmax, abs(v1 - v2))
			vmax = max(vmax, abs(v1))
		enddo
		write (*, '(A,Es10.2,A,F8.2,A,F8.2,A)') ' fast EFIE entries vs. Zelem_EMSURF: max relative difference', err, '   cost per entry', &
			(t2 - t1)/ns*1d6, ' us (Zelem_EMSURF', (t1 - t0)/ns*1d6, ' us)'
		write (*, '(A,Es10.2)') ' fast entries vs. Zelem_EMSURF: max difference / max entry of the sample', dmax/vmax
		if (quant%aefie == 1) call aefie_test_PLATE(quant, ns, pm, pn)
		deallocate (pm, pn)
	end subroutine fast_entry_test_PLATE

	!**** checks of the augmented EFIE entries on the sample of edge pairs pm, pn: k^2 X + D^T P D against Zelem_EMSURF, with
	! (D^T P D)_mn summed from Ptri_PLATE; the point sums of X and of D^T P against Zelem_parts_PLATE and Zet_exact_PLATE
	subroutine aefie_test_PLATE(quant, ns, pm, pn)
		implicit none
		type(quant_PLATE):: quant
		integer ns, pm(ns), pn(ns), k, ii, jj, t, em, en
		real(kind=8) e1, e2, e3, e4, lm, ln
		real(kind=8) Xm(3, quant%npt), Rm(3, quant%npt), Cm(quant%npt), Xn(3, quant%npt), Rn(3, quant%npt), Cn(quant%npt)
		complex(kind=8) v, zv, zs, ps, cst
		class(*), pointer:: qp
		qp => quant%em
		cst = BPACK_junit/(8d0*BPACK_pi**2*quant%freq*BPACK_eps0)
		e1 = 0d0
		e2 = 0d0
		e3 = 0d0
		e4 = 0d0
		do k = 1, ns
			em = pm(k)
			en = pn(k)
			call Zelem_EMSURF(em, en, v, qp)
			call Zelem_parts_PLATE(quant, em, en, zv, zs)
			e1 = max(e1, abs(quant%wavenum**2*zv + zs - v)/abs(v))
			associate (iu => quant%em%info_unk, xyz => quant%em%xyz)
				lm = sqrt(sum((xyz(:, iu(1, em)) - xyz(:, iu(2, em)))**2))
				ln = sqrt(sum((xyz(:, iu(1, en)) - xyz(:, iu(2, en)))**2))
				ps = 0d0
				do ii = 3, 4
					do jj = 3, 4
						ps = ps + (-1)**(ii + jj)*lm*ln*Ptri_PLATE(quant, iu(ii, em), iu(jj, en))
					enddo
				enddo
				e2 = max(e2, abs(ps - zs)/abs(zs))
				call edge_points_PLATE(quant, em, Xm, Rm, Cm)
				if (.not. edges_touch_PLATE(quant, em, en)) then
					call edge_points_PLATE(quant, en, Xn, Rn, Cn)
					e3 = max(e3, abs(Zpoints_vec_PLATE(quant%npt, quant%wavenum, cst, Xm, Rm, Xn, Rn) - zv)/abs(zv))
				endif
				t = iu(3, en)
				if (t /= iu(3, em) .and. t /= iu(4, em)) then
					call tri_points_PLATE(quant, t, Xn, Cn)
					e4 = max(e4, abs(Zpoints_et_PLATE(quant%npt, quant%em%integral_points, quant%wavenum, cst, Xm, Cm, Xn, Cn) &
						- Zet_exact_PLATE(quant, em, t))/abs(Zet_exact_PLATE(quant, em, t)))
				endif
			end associate
		enddo
		write (*, '(A,Es10.2,A,Es10.2)') ' augmented EFIE: max relative difference of k^2 X + D^T P D vs Zelem_EMSURF', e1, &
			', of D^T P D summed from the triangle pairs vs its part of Zelem_EMSURF', e2
		write (*, '(A,Es10.2,A,Es10.2)') ' augmented EFIE: point sums vs exact parts, X', e3, ', D^T P', e4
	end subroutine aefie_test_PLATE

	!**** entry between the grid unknowns gm and gn, numbered (class-1)*L*L + i1 + (i2-1)*L
	complex(kind=8) function Zentry_PLATE_g(quant, gm, gn)
		implicit none
		type(quant_PLATE):: quant
		integer gm, gn, L2, sm, sn
		L2 = quant%L**2
		sm = mod(gm - 1, L2)
		sn = mod(gn - 1, L2)
		Zentry_PLATE_g = Zentry_PLATE(quant, (gm - 1)/L2 + 1, mod(sm, quant%L) + 1, sm/quant%L + 1, (gn - 1)/L2 + 1, mod(sn, quant%L) + 1, sn/quant%L + 1)
	end function Zentry_PLATE_g

end module EMSURF_PLATE_MODULE

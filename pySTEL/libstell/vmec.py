#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
This library provides a python class for reading and handling VMEC
equilibrium data.
"""

# Libraries
from libstell.libstell import LIBSTELL, FourierRep

# Constants
SEARCH_TOL = 1.0E-12

# VMEC Class
class VMEC(FourierRep):
	"""Class for working with VMEC equilibria

	"""
	def __init__(self):
		super().__init__()
		self.nfp = None
		self.libStell = LIBSTELL()

	def read_wout(self,filename):
		"""Reads a VMEC wout_file

		This routine reads and initilizes the VMEC class
		with variable information from a VMEC wout file.

		Parameters
		----------
		file : str
			Path to wout file.
		"""
		import numpy as np
		import copy
		wout_dict = copy.deepcopy(self.libStell.read_wout(filename))
		for key in wout_dict:
			setattr(self, key, wout_dict[key])
		# (mu-nv) -> (mu+nv)
		self.xn = -self.xn
		self.xn_nyq = -self.xn_nyq
		# Half to full grid
		self.buco = self.h2f(self.buco)
		self.bvco = self.h2f(self.bvco)
		self.vp = self.h2f(self.vp)
		self.overr = self.h2f(self.overr)
		self.specw = self.h2f(self.specw)
		self.bdotb = self.h2f(self.bdotb)
		for mn in range(self.mnmax):
			self.lmns[:,mn] = self.h2fmn(self.lmns[:,mn],self.xm[mn])
		for mn in range(self.mnmax_nyq):
			self.bmnc[:,mn] = self.h2fmn(self.bmnc[:,mn],self.xm_nyq[mn])
			self.gmnc[:,mn] = self.h2fmn(self.gmnc[:,mn],self.xm_nyq[mn])
			self.bsupumnc[:,mn] = self.h2fmn(self.bsupumnc[:,mn],self.xm_nyq[mn])
			self.bsupvmnc[:,mn] = self.h2fmn(self.bsupvmnc[:,mn],self.xm_nyq[mn])
			self.bsubsmns[:,mn] = self.h2fmn(self.bsubsmns[:,mn],self.xm_nyq[mn])
			self.bsubumnc[:,mn] = self.h2fmn(self.bsubumnc[:,mn],self.xm_nyq[mn])
			self.bsubvmnc[:,mn] = self.h2fmn(self.bsubvmnc[:,mn],self.xm_nyq[mn])
		if self.iasym==1:
			for mn in range(self.mnmax):
				self.lmnc[:,mn] = self.h2fmn(self.lmnc[:,mn],self.xm[mn])
			for mn in range(self.mnmax_nyq):
				self.bmns[:,mn] = self.h2fmn(self.bmns[:,mn],self.xm_nyq[mn])
				self.gmns[:,mn] = self.h2fmn(self.gmns[:,mn],self.xm_nyq[mn])
				self.bsupumns[:,mn] = self.h2fmn(self.bsupumns[:,mn],self.xm_nyq[mn])
				self.bsupvmns[:,mn] = self.h2fmn(self.bsupvmns[:,mn],self.xm_nyq[mn])
				self.bsubsmnc[:,mn] = self.h2fmn(self.bsubsmnc[:,mn],self.xm_nyq[mn])
				self.bsubumns[:,mn] = self.h2fmn(self.bsubumns[:,mn],self.xm_nyq[mn])
				self.bsubvmns[:,mn] = self.h2fmn(self.bsubvmns[:,mn],self.xm_nyq[mn])
		# Calc Eplasma
		self.eplasma = 1.5*4*np.pi*np.pi*sum( self.vp * self.presf ) / self.ns
		# Get mn00
		self.mn00 = None; self.mn01 = None; self.mn10 = None
		for mn in range(self.mnmax):
			if self.xm[mn]==0 and self.xn[mn]==0:
				self.mn00 = mn
			if self.xm[mn]==0 and self.xn[mn]==self.nfp:
				self.mn01 = mn
			if self.xm[mn]==1 and self.xn[mn]==0:
				self.mn10 = mn

	def h2f(self,var_half):
		"""Half to full grid

		This routine takes a 1D field and interpolates it from the half
		to the full grid. For an ns sized array we assumes that the
		first index [0]=0 and is just a placeholder.

		Parameters
		----------
		var_half : list
			Variable on half grid
		Returns
		----------
		var_full : list
			Variable on full grid
		"""
		temp = var_half.copy()
		temp[0] = 1.5 * temp[1] - 0.5 * temp[2]
		temp[1:-1] = 0.5 * (temp[1:-1] + temp[2:])
		temp[-1] = 2.0 * temp[-1] - 1.0 * temp[-2]
		return temp

	def h2fmn(self,var_half,mmode):
		"""Half to full grid with Fourier interpolation

		This routine takes a 1D field and interpolates it from the half
		to the full grid taking care of even and odd mode parity. For 
		an ns sized array we assumes that the first index [0]=0 and 
		is just a placeholder.

		Parameters
		----------
		var_half : list
			Variable on half grid
		mmode : int
			Poloidal mode number
		Returns
		----------
		var_full : list
			Variable on full grid
		"""
		import numpy as np
		temp = var_half.copy()
		if np.mod(mmode,2) == 1:
			#factlo = 0.5*SQRT((k-1.0)/(k-1.5)) #orig
			#facthi = 0.5*SQRT((k-1.0)/(k-0.5)) #orig
			factlo = 0.5*np.sqrt(np.linspace(0,self.ns-1.0,self.ns)/np.linspace(-0.5,self.ns-1.5,self.ns))
			facthi = 0.5*np.sqrt(np.linspace(0,self.ns-1.0,self.ns)/np.linspace( 0.5,self.ns-0.5,self.ns))
			temp[1:-1] = factlo[1:-1]*temp[1:-1] + facthi[2:]*temp[2:]
			factlo = 2.0*np.sqrt((self.ns-1)/(self.ns-1.5))
			facthi =-1.0*np.sqrt((self.ns-1)/(self.ns-2.0))
			temp[-1] = factlo*temp[-1]+facthi*temp[-2]
			temp[0] = 0.0
		else:
			temp[1:-1] = 0.5*(temp[1:-1] + temp[2:])
			# Do ns
			temp[-1] = 2.0*temp[-1]-temp[-2]
			# Do 1
			temp[0] = 2.0*temp[1]-temp[2]
		return temp

	def calc_jll(self, theta, phi ):
		"""Compute parallel current density

		This routine computes the paralle current density 

		Parameters
		----------
		theta : ndarray
			Poloidal angle grid [rad]
		phi : ndarray
			Toroidal angle grid [rad]
		Returns
		----------
		jll : ndarray
			Parallel current density [A/m^2]
		"""
		b  = self.cfunct(theta,phi,self.bmnc,self.xm_nyq,self.xn_nyq)
		g  = self.cfunct(theta,phi,self.gmnc,self.xm_nyq,self.xn_nyq)
		bu = self.cfunct(theta,phi,self.bsubumnc,self.xm_nyq,self.xn_nyq)
		bv = self.cfunct(theta,phi,self.bsubvmnc,self.xm_nyq,self.xn_nyq)
		ju = self.cfunct(theta,phi,self.currumnc,self.xm_nyq,self.xn_nyq)
		jv = self.cfunct(theta,phi,self.currvmnc,self.xm_nyq,self.xn_nyq)

		if (self.iasym==1):
			b  = b + self.sfunct(theta,phi,self.bmns,self.xm_nyq,self.xn_nyq)
			g  = g + self.sfunct(theta,phi,self.gmns,self.xm_nyq,self.xn_nyq)
			bu = bu + self.sfunct(theta,phi,self.bsubumns,self.xm_nyq,self.xn_nyq)
			bv = bv + self.sfunct(theta,phi,self.bsubvmns,self.xm_nyq,self.xn_nyq)
			ju = ju + self.sfunct(theta,phi,self.currumns,self.xm_nyq,self.xn_nyq)
			jv = jv + self.sfunct(theta,phi,self.currvmns,self.xm_nyq,self.xn_nyq)
		jll = (bu*ju+bv*jv)/(g*b)
		return jll

	def calc_B_extrema(self, ntheta=64, nphi=64):
		"""Return refined equilibrium-wide |B| bounds and their locations.

		The FieldExtrema result contains b_min/b_max [T] and s, theta_VMEC,
		geometric phi [rad] at each extremum. All full-grid surfaces are
		scanned, with angular refinement of each surface's extrema.
		"""
		from libstell.second_invariant import field_extrema
		return field_extrema(self, ntheta=ntheta, nphi=nphi)

	def calc_j_invariant(self, s, alpha, b_mirror=4.9, phi_seed=None, **kwargs):
		"""Return the reduced second invariant for the well at the seed.

		s is normalized toroidal flux; alpha=theta_star-iota*phi [rad].
		b_mirror=E/mu [T]. Auto-seeding uses phi at the global |B| minimum.
		The BounceIntegral result's J_over_v is 2*integral sqrt(1-B/B_mirror)
		dl [m], including both bounce legs. Multiply by v for the velocity
		invariant or m*v for the momentum action. See the helper's docstring
		for search/quadrature controls and field-line approximation limits.
		"""
		from libstell.second_invariant import second_adiabatic_invariant
		if phi_seed is None:
			phi_seed = self.calc_B_extrema().phi_min
		return second_adiabatic_invariant(self, s, alpha, b_mirror,
			phi_seed=phi_seed, **kwargs)

	def calc_j_invariant_grid(self, b_mirror=4.9, rho=None, nalpha=128,
			phi_seed=None, **kwargs):
		"""Return JInvariantGrid on rho=sqrt(s), alpha in [0,2*pi).

		Defaults: 64 positive radii through the LCFS and 128 distinct alpha
		values. Undefined actions are NaN with an accompanying status array.
		The magnetic axis is excluded from the line integral. One common seed
		section is chosen at the global |B| minimum when phi_seed is None.
		"""
		from libstell.second_invariant import invariant_rho_grid
		return invariant_rho_grid(self, b_mirror=b_mirror, rho=rho,
			nalpha=nalpha, phi_seed=phi_seed, **kwargs)

	def plot_j_invariant_rho(self, b_mirror=4.9, rho=None, nalpha=128,
			phi_seed=None, ax=None, levels=20, cmap="viridis", **kwargs):
		"""Plot polar J/v contours; return (figure, polar axes, JInvariantGrid).

		The radius is rho=sqrt(s) and the angle is the field-line label alpha.
		Accepts a polar Matplotlib axes and the calculation's convergence
		controls. The periodic seam is closed without repeating a calculation.
		cmap accepts a Matplotlib colormap name or Colormap (default: viridis).
		"""
		from libstell.second_invariant import plot_invariant_rho
		grid = self.calc_j_invariant_grid(b_mirror=b_mirror, rho=rho,
			nalpha=nalpha, phi_seed=phi_seed, **kwargs)
		return plot_invariant_rho(grid, ax=ax, levels=levels, cmap=cmap)

	def calc_magwell(self):
		"""Compute Magnetic Well vs Hill

		This routine computes the magnetic well according to the
		formula in:
		https://fusion.gat.com/pubs-ext/ComPlasmaPhys/A22135.pdf
		which is essentially
				 V * ( 2 * mu0 * p'/V' + d<B^2>/drho)
			W =  ------------------------------------
			                <B^2>

		Returns
		----------
		W : ndarray
			Well (W>0) / Hill (W<0) Stability Parameter
		"""
		import numpy as np
		p = np.squeeze(self.presf)
		vp = np.squeeze(self.vp)
		V  = np.cumsum(vp)*4*np.pi*np.pi/self.ns
		Bsqav = np.squeeze(self.bdotb)
		pp = np.gradient(p)
		dBsqav = np.gradient(Bsqav)
		return V * ( 8E-7 * np.pi * pp / vp + dBsqav)/Bsqav

	def calc_covariant_tensor(self,theta,phi):
		"""
		Computes the covariant metric tensor g_ij(s_full, theta, phi) in VMEC coordinates.

		Parameters
		----------
		theta : ndarray
			Poloidal angle grid [rad]
		phi : ndarray
			Toroidal angle grid [rad]

		Description
		-----------
		This function evaluates the covariant basis vectors
			e_i = ∂x/∂q^i
		where q = (s, u, v) are the VMEC coordinates. The covariant vectors are expressed in the Cartesian basis (ex, ey, ez) as:

        e_s = (dR/ds * cos(v)) ex
              + (dR/ds * sin(v)) ey
              + (dZ/ds)          ez

        e_u = (dR/du * cos(v)) ex
              + (dR/du * sin(v)) ey
              + (dZ/du)          ez

        e_v = [dR/dv * cos(v) - R * sin(v)] ex
              + [dR/dv * sin(v) + R * cos(v)] ey
              + (dZ/dv)  ez
    	
     	The covariant metric tensor is then constructed as

			g_ij = e_i · e_j ,

		and arranged in the 3x3 block

			g = [ g_ss   g_su   g_sv
				  g_us   g_uu   g_uv
				  g_vs   g_vu   g_vv ]

		Each component g_ij is returned on the full VMEC spatial grid and therefore
		has shape (ns, ntheta, nphi), where ns is the radial grid defined in the
		VMEC equilibrium and (ntheta, nphi) are determined by the shapes of the
		input arrays `theta` and `phi`.

		Returns
		-------
		g : dict
			The covariant tensor components returned as:
				- a dictionary with keys ("ss","su","sv","us","uu","uv","vs","vu","vv"),
				each mapped to an array g_ij[s,theta,phi]
		"""
		import numpy as np
		s = np.linspace(0,1,self.ns)
		ds = s[1]-s[0]
		s[0] = ds/10000 # to avoid division by zero
		
		## Compute radial derivatives, dR/ds and dZ/ds, as in flx2cyl of vmec_utils.f
		## odd m modes interpolate as sqrt(s), while even m modes scale with s
		rmnc = np.zeros((self.ns,self.mnmax))
		zmns = np.zeros((self.ns,self.mnmax))
		drmnc_ds = np.zeros((self.ns,self.mnmax))
		dzmns_ds = np.zeros((self.ns,self.mnmax))
		if self.iasym==1:
			rmns = np.zeros((self.ns,self.mnmax))
			zmnc = np.zeros((self.ns,self.mnmax))
			drmns_ds = np.zeros((self.ns,self.mnmax))
			dzmnc_ds = np.zeros((self.ns,self.mnmax))

		slow = np.concatenate((s[:-1],[s[-2]]))
		shigh = np.concatenate((s[1:],[s[-1]]))
		#
		wlow_even  = 1 - (s-slow)/ds
		whigh_even = (s-slow) / ds
		dwlow_even = -1/ds
		dwhigh_even = 1/ds
		# 
		wlow_odd = wlow_even * np.sqrt(s)/np.sqrt(slow)
		wlow_odd[0] = 0.0
		whigh_odd = whigh_even * np.sqrt(s)/np.sqrt(shigh)
		whigh_odd[0] = np.sqrt(s[0]) / np.sqrt(s[1])
		dwlow_odd = - (3*np.sqrt(s)-shigh/np.sqrt(s)) / (2*ds*np.sqrt(slow))
		dwlow_odd[0] = 0.0
		dwhigh_odd =  (3*np.sqrt(s)-slow/np.sqrt(s)) / (2*ds*np.sqrt(shigh))
		dwhigh_odd[0] = 1 / (2*np.sqrt(s[0])*np.sqrt(s[1]))

		for imn,m in enumerate(self.xm.ravel()):
			rmnc_low = np.concatenate((self.rmnc[0:-1,imn],[self.rmnc[-2,imn]])) 
			rmnc_high = np.concatenate((self.rmnc[1:,imn],[self.rmnc[-1,imn]]))
			zmns_low = np.concatenate((self.zmns[0:-1,imn],[self.zmns[-2,imn]])) 
			zmns_high = np.concatenate((self.zmns[1:,imn],[self.zmns[-1,imn]]))
			#
			if self.iasym==1:
				rmns_low = np.concatenate((self.rmns[0:-1,imn],[self.rmns[-2,imn]])) 
				rmns_high = np.concatenate((self.rmns[1:,imn],[self.rmns[-1,imn]]))
				zmnc_low = np.concatenate((self.zmnc[0:-1,imn],[self.zmnc[-2,imn]])) 
				zmnc_high = np.concatenate((self.zmnc[1:,imn],[self.zmnc[-1,imn]]))
    
			if(int(m)%2 == 0):
				drmnc_ds[:,imn] = rmnc_low*dwlow_even + rmnc_high*dwhigh_even
				dzmns_ds[:,imn] = zmns_low*dwlow_even + zmns_high*dwhigh_even
				rmnc[:,imn] = rmnc_low*wlow_even + rmnc_high*whigh_even
				zmns[:,imn] = zmns_low*wlow_even + zmns_high*whigh_even
				#
				if self.iasym==1:
					drmns_ds[:,imn] = rmns_low*dwlow_even + rmns_high*dwhigh_even
					dzmnc_ds[:,imn] = zmnc_low*dwlow_even + zmnc_high*dwhigh_even
					rmns[:,imn] = rmns_low*wlow_even + rmns_high*whigh_even
					zmnc[:,imn] = zmnc_low*wlow_even + zmnc_high*whigh_even
					
			else:
				drmnc_ds[:,imn] = rmnc_low*dwlow_odd + rmnc_high*dwhigh_odd
				dzmns_ds[:,imn] = zmns_low*dwlow_odd + zmns_high*dwhigh_odd
				rmnc[:,imn] = rmnc_low*wlow_odd + rmnc_high*whigh_odd
				zmns[:,imn] = zmns_low*wlow_odd + zmns_high*whigh_odd
				#
				if self.iasym==1:
					drmns_ds[:,imn] = rmns_low*dwlow_odd + rmns_high*dwhigh_odd
					dzmnc_ds[:,imn] = zmnc_low*dwlow_odd + zmnc_high*dwhigh_odd
					rmns[:,imn] = rmns_low*wlow_odd + rmns_high*whigh_odd
					zmnc[:,imn] = zmnc_low*wlow_odd + zmnc_high*whigh_odd			

		R = self.cfunct(theta,phi,rmnc,self.xm,self.xn)
		Z = self.sfunct(theta,phi,zmns,self.xm,self.xn)
		dRds = self.cfunct(theta,phi,drmnc_ds,self.xm,self.xn)
		dZds = self.sfunct(theta,phi,dzmns_ds,self.xm,self.xn)
		if self.iasym==1:
			R += self.sfunct(theta,phi,rmns,self.xm,self.xn)
			Z += self.cfunct(theta,phi,zmnc,self.xm,self.xn)
			dRds += self.sfunct(theta,phi,drmns_ds,self.xm,self.xn)
			dZds += self.cfunct(theta,phi,dzmnc_ds,self.xm,self.xn)

		# Compute poloidal and toroidal derivatives using the harmonics
		xm2d  = np.broadcast_to(self.xm.T,(self.ns,self.mnmax))
		xn2d  = np.broadcast_to(self.xn.T,(self.ns,self.mnmax))
		#
		dRdu = self.sfunct(theta,phi,-xm2d*rmnc,self.xm,self.xn)
		dRdv = self.sfunct(theta,phi,-xn2d*rmnc,self.xm,self.xn)
		dZdu = self.cfunct(theta,phi,xm2d*zmns,self.xm,self.xn)
		dZdv = self.cfunct(theta,phi,xn2d*zmns,self.xm,self.xn)
		if self.iasym==1:
			dRdu += self.cfunct(theta,phi,xm2d*rmns)
			dRdv += self.cfunct(theta,phi,xn2d*rmns)
			dZdu += self.sfunct(theta,phi,-xm2d*zmnc)
			dZdv += self.sfunct(theta,phi,-xn2d*zmnc)

		# Now compute covariant tensor
		g = {}
		g['ss'] = dRds**2 + dZds**2
		g['su'] = dRds*dRdu + dZds*dZdu
		g['sv'] = dRds*dRdv+ dZds*dZdv
		g['uu'] = dRdu**2 + dZdu**2
		g['uv'] = dRdu*dRdv + dZdu*dZdv
		g['vv'] = dRdv**2 + dZdv**2 + R**2
		# g is a symmetric matrix
		g['us'] = g['su']
		g['vs'] = g['sv']
		g['vu'] = g['uv']

		return g
 
	def calc_grad_rhosq(self):
		"""
		Computes the flux-surface average <|∇ρ|²>, where ρ = sqrt(s) and s
		is the normalized toroidal flux, s = phi_t / phi_t_LCFS

		Description
		-----------
		This function computes the quantity

			<|∇ρ|²> = <|∇s|²> / (4 ρ²) ,

		where |∇s|² = g^(ss) = ( g_uu * g_vv - g_uv * g_vu ) / det(g).

		Here g_ij are the covariant metric tensor components,
		det(g) = J² is the determinant of the covariant metric,
		and J is the VMEC Jacobian.

		The flux-surface average of any scalar-field Q is given by

			<Q> = (1 / (dV/ds))  ∫₀^{2π} ∫₀^{2π}  J(s,u,v) * Q(s,u,v)  du dv.

		The flux-surface average of |∇ρ|² becomes

			<|∇ρ|²> =
				(1 / (dV/ds))
				∫₀^{2π} ∫₀^{2π}
					J * ( g_uu * g_vv - g_uv * g_vu ) /
						( J² * 4 ρ² )
				du dv .

		Returns
		-------
		avgrho2 : ndarray
			An array of size (ns,) containing the flux-surface averaged values
			<|∇ρ|²> on each VMEC radial grid point s.
		"""
		import numpy as np
		nu = 200
		nv = 500
		theta = np.linspace(0,2*np.pi,nu).reshape(-1,1)
		phi   = np.linspace(0,2*np.pi,nv).reshape(-1,1)
		s     = np.linspace(0,1,self.ns)
		rho   = np.sqrt(s)
		#
		g = self.calc_covariant_tensor(theta=theta,phi=phi)
		guu = g['uu']
		gvv = g['vv']
		guv = g['uv']
		#
		dVds = self.vp[:].flatten() * (4*np.pi*np.pi)
		# Jacobian
		J = self.cfunct(theta,phi,self.gmnc,self.xm_nyq,self.xn_nyq)
		if(self.iasym==1):
			J = J + self.sfunct(theta,phi,self.gmns,self.xm_nyq,self.xn_nyq)
		integrand = (guu*gvv - guv*guv) / (np.abs(J))
		integral = np.trapezoid(integrand,x=phi.ravel(),  axis=2)
		integral = np.trapezoid(integral, x=theta.ravel(),axis=1)
		# Since at rho=0 there is an indetermination, we linearly interpolate:
		avgrho2 = np.zeros_like(rho)
		avgrho2[1:] = integral[1:] / (4.0 * dVds[1:] * rho[1:]**2)
		avgrho2[0] = ( -avgrho2[2]*rho[1] + avgrho2[1]*rho[2] ) / (rho[2]-rho[1])
		#		
		return avgrho2

	def calc_grad_rho(self):
		"""
		Computes the flux-surface average <|∇ρ|>, where ρ = sqrt(s) and s
		is the normalized toroidal flux, s = phi_t / phi_t_LCFS

		Description
		-----------
		This function computes the quantity

			<|∇ρ|> = <|∇s|> / (2 ρ) ,

		where |∇s|² = g^(ss) = ( g_uu * g_vv - g_uv * g_vu ) / det(g).

		Here g_ij are the covariant metric tensor components,
		det(g) = J² is the determinant of the covariant metric,
		and J is the VMEC Jacobian.

		The flux-surface average of any scalar-field Q is given by

			<Q> = (1 / (dV/ds))  ∫₀^{2π} ∫₀^{2π}  J(s,u,v) * Q(s,u,v)  du dv.

		The flux-surface average of |∇ρ| becomes

			<|∇ρ|> =
				(1 / (dV/ds))
				∫₀^{2π} ∫₀^{2π}
					( sqrt[g_uu * g_vv - g_uv * g_vu] ) /
						( 2 ρ )
				du dv .

		Returns
		-------
		avgrho : ndarray
			An array of size (ns,) containing the flux-surface averaged values
			<|∇ρ|> on each VMEC radial grid point s.
		"""
		import numpy as np
		nu = 200
		nv = 500
		theta = np.linspace(0,2*np.pi,nu).reshape(-1,1)
		phi   = np.linspace(0,2*np.pi,nv).reshape(-1,1)
		s     = np.linspace(0,1,self.ns)
		rho   = np.sqrt(s)
		#
		g = self.calc_covariant_tensor(theta=theta,phi=phi)
		guu = g['uu']
		gvv = g['vv']
		guv = g['uv']
		#
		dVds = self.vp[:].flatten() * (4*np.pi*np.pi)
		# It's important to keep rho inside the integrand instead of diving afterwards
		# otherwise the integral will diverge close to the axis
		integrand = np.sqrt(guu*gvv - guv*guv)
		integral = np.trapezoid(integrand,x=phi.ravel(),  axis=2)
		integral = np.trapezoid(integral, x=theta.ravel(),axis=1)
		# Because at rho=0 the integrand is Nan, we linearly interpolate:
		avgrho = np.zeros_like(rho)
		avgrho[1:] = integral[1:] / (2*dVds[1:]*rho[1:])
		avgrho[0] = ( -avgrho[2]*rho[1] + avgrho[1]*rho[2] ) / (rho[2]-rho[1])
		#		
		return avgrho

	def calc_susceptance(self):
		"""Compute susceptance matrix elements 

		This routine calculates the susceptance matrix elements
		S11, S12, S21, S22.

		Returns
		----------
		S11 : ndarray
			Susceptance matrix elements S11
		S12 : ndarray
			Susceptance matrix elements S11
		S21 : ndarray
			Susceptance matrix elements S11
		S22 : ndarray
			Susceptance matrix elements S11
		"""
		import numpy as np
		nu = 64
		nv = 128
		theta = np.linspace([0],[2*np.pi],nu)
		phi   = np.linspace([0],[2*np.pi],nv)
		# Create derivatives
		xm2d  = np.broadcast_to(self.xm.T,(self.ns,self.mnmax))
		xn2d  = np.broadcast_to(self.xn.T,(self.ns,self.mnmax))
		rumns = - xm2d * self.rmnc
		rvmns = - xn2d * self.rmnc
		zumnc =   xm2d * self.zmns
		zvmnc =   xn2d * self.zmns
		lumnc =   xm2d * self.lmns
		lvmnc =   xn2d * self.lmns
		if self.iasym==1:
			rumnc =   xm2d * self.rmns
			rvmnc =   xn2d * self.rmns
			zumns = - xm2d * self.zmnc
			zvmns = - xn2d * self.zmnc
			lumns = - xm2d * self.lmnc
			lvmns = - xn2d * self.lmnc
		r = self.cfunct(theta,phi,self.rmnc,self.xm,self.xn)
		g = self.cfunct(theta,phi,self.gmnc,self.xm_nyq,self.xn_nyq)
		ru = self.sfunct(theta,phi,rumns,self.xm,self.xn)
		rv = self.sfunct(theta,phi,rvmns,self.xm,self.xn)
		zu = self.cfunct(theta,phi,zumnc,self.xm,self.xn)
		zv = self.cfunct(theta,phi,zvmnc,self.xm,self.xn)
		lu = self.cfunct(theta,phi,lumnc,self.xm,self.xn)
		lv = self.cfunct(theta,phi,lvmnc,self.xm,self.xn)
		if self.iasym==1:
			r  = r  + self.sfunct(theta,phi,self.rmns,self.xm,self.xn)
			g  = g  + self.sfunct(theta,phi,self.gmns,self.xm_nyq,self.xn_nyq)
			ru = ru + self.cfunct(theta,phi,rumnc,self.xm,self.xn)
			rv = rv + self.cfunct(theta,phi,rvmnc,self.xm,self.xn)
			zu = zu + self.sfunct(theta,phi,zumns,self.xm,self.xn)
			zv = zv + self.sfunct(theta,phi,zvmns,self.xm,self.xn)
			lu = lu + self.sfunct(theta,phi,lumns,self.xm,self.xn)
			lv = lv + self.sfunct(theta,phi,lvmns,self.xm,self.xn)
		# Calc suscpetance matrices
		scale_fact = 1.0 / ( 4 * np.pi * np.pi )
		S11 = ( ru * ru + zu * zu)
		S21 = ( ru * rv + zu * zv)
		S12 = ( S21 * ( 1.0 + lu ) - S11 * lv )
		S22 = ( ( rv * rv + zv * zv + r * r ) * ( 1.0 + lu ) - S21 * lv )
		phi = np.squeeze(phi)
		theta = np.squeeze(theta)
		S11 = np.trapezoid(S11 / g, x=phi, axis=2)
		S12 = np.trapezoid(S12 / g, x=phi, axis=2)
		S21 = np.trapezoid(S21 / g, x=phi, axis=2)
		S22 = np.trapezoid(S22 / g, x=phi, axis=2)
		S11 = np.trapezoid(S11, x=theta, axis=1)*scale_fact
		S12 = np.trapezoid(S12, x=theta, axis=1)*scale_fact
		S21 = np.trapezoid(S21, x=theta, axis=1)*scale_fact
		S22 = np.trapezoid(S22, x=theta, axis=1)*scale_fact
		return S11,S12,S21,S22

	def calcNormals2D(self,theta,phi,ns=None):
		"""Returns the 2D surface normals over a domain
		
		This routine calculates the 2D outward directed normals for a
		given surface.  Here the normals always lie in the a plane
		of constant toroidal angle.

		Parameters
		----------
		theta : list
			Poloidal angles at which to evaluate normals [rad]
		phi  : list
			Toroidal angles at which to evaluate normals [rad]
		s    : int
			Radial index at which to evaluate normals (default: ns)

		Returns
		----------
		nr : ndarray
			Cylindical radial surface normal (normalized)
		nz : numpy array
			Cylindrical vertical surface normal (normalized)
		"""
		import numpy as np
		if type(ns) is type(None):
			ns = self.ns-1
		r = self.cfunct(theta,phi,self.rmnc,self.xm,self.xn)
		z = self.sfunct(theta,phi,self.zmns,self.xm,self.xn)
		rumns = -self.rmnc*np.tile(self.xm,(1,self.ns)).T
		zumnc =  self.zmns*np.tile(self.xm,(1,self.ns)).T
		ru = self.sfunct(theta,phi,rumns,self.xm,self.xn)
		zu = self.cfunct(theta,phi,zumnc,self.xm,self.xn)
		nr =  r[ns,:,:]*zu[ns,:,:]
		nz = -r[ns,:,:]*ru[ns,:,:]
		n  = np.sqrt(nr*nr+nz*nz)
		return nr/n, nz/n


	def getSpline(self,*args,**kwargs):
		"""Returns a profile in the AUX_S/F form

		This routine returns the pressure, current or rotational
		transform profile in the form AUX form used by the VMEC input
		spline routines.

		Parameters
		----------
		ns : int (optional)
			Number of gridpoints in toroidal flux to use (default ns<=100)
		s : list (optional)
			List of points in normalized toroidal flux to use
		profile : string (optional)
			Which field to use (presf, jcurv, iotaf; default: iotaf)
		lprint : boolean (optional)
			Print the arrays to the screen (default: False)
		Returns
		----------
		aux_s : list
			Array of normalized toroidal flux knots
		aux_f : list
			Array of pressure values [Pa]
		"""
		import numpy as np
		ns_out  = kwargs.get('ns',min(self.ns,100))
		aux_s  = kwargs.get('s',None)
		f_type  = kwargs.get('profile','iotaf')
		lprint  = kwargs.get('lprint',False)
		if type(aux_s) is type(None):
			aux_s = np.linspace(0,1,ns_out)
		if len(aux_s) > 100:
			print(' ERROR: number of toroidal points must be <=100')
			return [],[]
		s = np.linspace(0,1,self.ns)
		f = getattr(self,f_type).flatten()
		aux_f = np.interp(aux_s,s,f)
		if lprint:
			print(rf'  AUX_S = {aux_s}')
			print(rf'  AUX_F = {aux_f}')
		return aux_s,aux_f

	def getCurrentPoloidal(self,ns=-1):
		"""Returns the poloidal total current

		This routine returns the total poloidal current as used by the
		BNORM code.

		Returns
		----------
		curpol : float
			Total poloidal current B_v*2*pi/nfp (m=0,n=0)
		ns : int
		  Surface to evaluate (default edge)
		"""
		import numpy as np
		curpol = 1.0
		if ns < 0:
			ns_val = self.ns-1
		else:
			ns_val = ns
		for mn in range(self.mnmax_nyq):
			if (self.xm_nyq[mn]==0 and self.xn_nyq[mn]==0):
				curpol = 2.0*self.bsubvmnc[ns_val,mn]*np.pi/self.nfp 
		return curpol

	def getCurrentToroidal(self,ns=-1):
		"""Returns the toroidal total current

		This routine returns the net toroidal current enclosed by
		the LCFS

		Returns
		----------
		curtor : float
			Total toroidal current -2*pi*B_u(s=1,m=0,n=0)/mu0 [A]
		ns : int
		  Surface to evaluate (default edge)
		"""
		import numpy as np
		curtor = -1
		if ns < 0:
			ns_val = self.ns-1
		else:
			ns_val = ns
		mu0 = 4*np.pi*1E-7
		for mn in range(self.mnmax_nyq):
			if (self.xm_nyq[mn]==0 and self.xn_nyq[mn]==0):
				curtor = -2.0*np.pi*self.bsubumnc[ns_val,mn]/mu0
		return curtor

	def getiota(self,s):
		"""Returns the rotational transform

		This routine returns the rotational transform given a value
		of normalized toroidal flux.

		Parameters
		----------
		s : float
			Normalized toroidal flux [arb]

		Returns
		----------
		iota : float
			Rotational Transform [arb]
		"""
		import numpy as np
		x = np.linspace(0,1,self.ns)
		f = np.squeeze(self.iotaf)
		return np.interp(s,x,f)

	def getiotaprime(self,s):
		"""Returns the derivative of the rotational transform

		This routine returns the derivative of the rotational 
		transform given a value of normalized toroidal flux.

		Parameters
		----------
		s : float
			Normalized toroidal flux [arb]

		Returns
		----------
		iotap : float
			Rotational Transform Derivative diota/ds [arb]
		"""
		import numpy as np
		x = np.linspace(0,1,self.ns)
		f = np.diff(np.squeeze(self.iotaf),prepend=0)*(self.ns-1)
		return np.interp(s,x,f)

	def getpressure(self,s):
		"""Returns the pressure

		This routine returns the pressure given a value
		of normalized toroidal flux.

		Parameters
		----------
		s : float
			Normalized toroidal flux [arb]

		Returns
		----------
		pressure : float
			Pressure [Pa]
		"""
		import numpy as np
		x = np.linspace(0,1,self.ns)
		f = np.squeeze(self.presf)
		return np.interp(s,x,f)

	def getpressureprime(self,s):
		"""Returns the derivative of the pressure profile

		This routine returns the derivative of the pressure 
		profile given a value of normalized toroidal flux.

		Parameters
		----------
		s : float
			Normalized toroidal flux [arb]

		Returns
		----------
		pressurep : float
			Pressure Derivative dpressure/ds [Pa]
		"""
		import numpy as np
		x = np.linspace(0,1,self.ns)
		f = np.gradient(np.squeeze(self.presf),x,edge_order=2)
		return np.interp(s,x,f)

	def getBcyl(self,R,phi,Z):
		"""Wrapper to the GetBcyl_WOUT function

		This routine wrappers the GetBcyl_WOUT function found in
		vmec_utils.  It takes R, phi, and Z as inputs and returns
		the Br, Bphi, Bz, s, and u values at that point.A status flag
		is also returned (info) which indicates
			 0: successfully find s,u point
			-1: did not converge
			-3: sflux > 1, probably

		Parameters
		----------
		R : real
			Cylindical R coordinate [m].
		phi : real
			Cylindical phi coordinate [rad].
		Z : real
			Cylindical Z coordinate [m].
		Returns
		-------
		br : real
			Magnetic field in cylindrical R direction [T].
		bphi : real
			Magnetic field in cylindrical phi direction [T].
		bz : real
			Magnetic field in cylindrical Z direction [T].
		s : real
			Normalized toroidal flux coordinate [arb].
		u : real
			Poloidal angle coordinate (VMEC angle) [rad].
		info: int
			Status of inverse lookup.
		"""
		return self.libStell.vmec_getBcyl_wout(R,phi,Z)

	def get_flxcoord(self,s,u,v):
		"""Wrapper to the get_flxcoord function

		This routine wrappers the get_flxcoord function found in
		vmec_utils.  It takes s, u, and v as inputs and returns
		the R, phi, Z, dRds, dZds, dRdu, and dZdu values at that
		point.

		Parameters
		----------
		s : real
			Normalized toroidal flux (VMEC).
		u : real
			Poloidal angle [rad] (VMEC)
		v : real
			Toroidal angle [rad] [VMEC]

		Returns
		-------
		R : real
			Cylindical R coordinate [m].
		phi : real
			Cylindical phi coordinate [rad].
		Z : real
			Cylindical Z coordinate [m].
		dRds : real
			Derivative of R coordiante with respect to s (dR/ds)
		dZds : real
			Derivative of Z coordiante with respect to s (dZ/ds)
		dRdu : real
			Derivative of R coordiante with respect to u (dR/du)
		dZdu : real
			Derivative of Z coordiante with respect to u (dZ/du)
		dRdv : real
			Derivative of R coordiante with respect to v (dR/dv)
		dZdv : real
			Derivative of Z coordiante with respect to v (dZ/dv)
		"""
		return self.libStell.vmec_get_flxcoord(s,u,v)

	def getTheta(self,s,thetastar,phi):
		"""Returns VMEC theta coordaintes given theta-star

		This routine returns the poloidal theta coordinate given the 
		VMEC theta-star coordinate.  Theta-start is the VMEC poloidal
		coordinate and theta is the poloidal coordiante of the field
		line where.
		theta-star = theta + lambda(s,theta,phi)

		Parameters
		----------
		s : real
			VMEC radial coordinate [0,1]
		thetastar : real
			VMEC poloidal coordiante [rad]
		phi : real
			VMEC toroidal coordiante [rad]

		Returns
		----------
		theta : real
			Poloidal coordinate of field line [rad]
		"""
		import numpy as np
		from scipy import interpolate
		ph = np.mod(phi,np.pi*2.0)
		cosnp = np.squeeze(np.cos(self.xn*ph))
		sinnp = np.squeeze(np.sin(self.xn*ph))
		dth = 1.0
		n1 = 0
		th = np.mod(thetastar,np.pi*2)
		th1 = th
		# interpolate in s
		x = np.linspace(0,1,self.ns)
		f = interpolate.interp1d(x, self.lmns, axis=0)
		lmns = f(s)
		f = interpolate.interp1d(x, self.lmns*np.tile(self.xm,self.ns).T, axis=0)
		lumnc = f(s)
		while abs(dth) >= SEARCH_TOL and n1 < 500:
			cosmt = np.squeeze(np.cos(self.xm*th))
			sinmt = np.squeeze(np.sin(self.xm*th))
			lam = np.sum(lmns*(sinmt*cosnp+cosmt*sinnp))
			lamu = np.sum(lumnc*(cosmt*cosnp-sinmt*sinnp))
			dth = -(th + lam - th1)/(1.0+lamu)
			n1 = n1 + 1
			th = th + 0.5 *dth
		return th

	def plotfieldlines(self,sval,*args,**kwargs):
		"""Plots a 3D flux surface with the field lines traced on it

		This routine creates a plot of a flux surface with a field line traced on it

		Parameters
		----------
		svals : int
			Surface to generate in ns
		plot3D : plot3D object (optional)
			Plotting object to render to.

		"""
		import numpy as np
		from libstell.plot3D import PLOT3D 
		print('!!!!! NOT IMPLMENTED!!!!!')
		return
		# Handle input arguments
		plt  = kwargs.get('plot3D',None)
		color = kwargs.get('color','red')
		lrender = False
		if not plt:
			plt = PLOT3D()
			lrender = True
		plt = PLOT3D()
		# Make plots of fieldlines
		s   = float(sval)/float(self.ns-1)
		maxpnt=128
		phi_arr = np.linspace(-np.pi,np.pi,maxpnt)
		zeta_arr = phi_arr*self.nfp
		x=[]; y=[]; z=[]
		for zeta in zeta_arr:
			phi = zeta/self.nfp
			thetastar = zeta*self.iotaf[sval]
			theta = self.getTheta(s,thetastar,phi)
			if theta < 0: theta = theta + 2.0*np.pi
			R = 0.0; Z = 0.0;
			for mn in range(self.mnmax):
				arg = 2.0*np.pi*(self.xm[mn]*theta+self.xn[mn]*phi)
				R = R + np.cos(arg)*self.rmnc[sval,mn]
				Z = Z + np.sin(arg)*self.zmns[sval,mn]
			x.extend([R*np.cos(phi)])
			y.extend([R*np.sin(phi)])
			z.extend([Z])
		points_array = np.squeeze(np.array([x,y,z])).T
		print(points_array.shape)
		# Convert numpy array to VTK points
		points=plt.vertexToPoints(points_array)
		plt.add3Dline(points,linewidth=2,color='black')

		# Make 3D flux surface plot
		theta = np.linspace([0],[np.pi*2],360)
		phi = np.linspace([0],[np.pi*2],360)
		r = self.cfunct(theta,phi,self.rmnc,self.xm,self.xn)
		z = self.sfunct(theta,phi,self.zmns,self.xm,self.xn)
		self.isotoro(r,z,phi,sval-16,color=color,plot3D=plt)
		# Render if requested
		if lrender: plt.render()

	def boundary_spectrum(self, s_index=-1, floor_rel=1.0E-6,
	                      warn_rel=1.0E-4, show=True):
		"""Plot the boundary Fourier spectrum to judge mode sufficiency.

		A VMEC boundary is well resolved when its R,Z Fourier amplitudes
		decay smoothly to a small floor BEFORE the highest retained mode.
		If the highest-m (or highest-n) amplitudes are still a sizeable
		fraction of the peak, the boundary is truncated mid-decay, giving
		Gibbs ripple at sharp tips/divertor legs. Re-running VMEC with
		larger MPOL (and NTOR) is the cure at the source.

		Parameters
		----------
		s_index : int
			Radial surface to analyse (-1 = LCFS, the relevant one).
		floor_rel : float
			Reference "well-resolved" floor, relative to the peak.
		warn_rel : float
			Threshold above which the highest mode is flagged
			under-resolved.
		show : bool
			Call plt.show() before returning.

		Returns
		-------
		fig : matplotlib Figure
		"""
		import numpy as np
		import matplotlib.pyplot as plt
		nfp = max(int(self.nfp), 1)
		m = np.asarray(self.xm).ravel().astype(float)
		n = np.asarray(self.xn).ravel().astype(float) / nfp
		# Total amplitude per (m,n): sqrt(cos^2+sin^2) so it is
		# convention- and stellarator-symmetry-agnostic.
		ramp = np.asarray(self.rmnc)[s_index, :].astype(float) ** 2
		zamp = np.asarray(self.zmns)[s_index, :].astype(float) ** 2
		if getattr(self, 'iasym', 0) == 1:
			ramp = ramp + np.asarray(self.rmns)[s_index, :].astype(float) ** 2
			zamp = zamp + np.asarray(self.zmnc)[s_index, :].astype(float) ** 2
		ramp = np.sqrt(ramp); zamp = np.sqrt(zamp)
		rpk = ramp.max() if ramp.max() > 0 else 1.0
		zpk = zamp.max() if zamp.max() > 0 else 1.0
		rrel = ramp / rpk; zrel = zamp / zpk

		def _envelope(x, y):
			# max |coeff| at each distinct mode value, clean envelope
			xs = np.unique(x)
			return xs, np.array([y[x == xv].max() for xv in xs])

		mmax = m.max(); nmax = np.abs(n).max()

		fig, ax = plt.subplots(1, 2, figsize=(13, 5))
		fig.suptitle('VMEC boundary spectrum (s_index=%d)  mpol-1=%d '
		             'ntor=%d' % (s_index, int(mmax), int(nmax)))
		for a, xv, lab in ((ax[0], m, 'poloidal m'),
		                   (ax[1], n, 'toroidal n')):
			mx, ry = _envelope(xv, rrel)
			_, zy = _envelope(xv, zrel)
			a.semilogy(mx, np.maximum(ry, 1e-20), 'o-', ms=4,
			           color='tab:blue', label='|Rmn|/peak')
			a.semilogy(mx, np.maximum(zy, 1e-20), 's-', ms=4,
			           color='tab:red', label='|Zmn|/peak')
			a.axhline(floor_rel, color='g', ls='--',
			          label='floor %.0e' % floor_rel)
			a.axhline(warn_rel, color='orange', ls=':',
			          label='warn %.0e' % warn_rel)
			a.set_xlabel(lab); a.set_ylabel('relative amplitude')
			a.set_ylim(1e-12, 2.0); a.legend(fontsize=8)
			a.set_title(lab.split()[0])

		# Judge sufficiency on the highest SIGNIFICANT mode, not the
		# highest stored one.  VMEC zero-pads (m,n) above those actually
		# present in the prescribed boundary; reading "decayed" off that
		# padding is misleading.  A hard cliff from a sizeable amplitude
		# straight to zero means the BOUNDARY INPUT (RBC/ZBS) was
		# truncated before the spectrum finished decaying.
		amp = np.maximum(rrel, zrel)
		sig = amp > floor_rel
		m_top = int(m.max()); n_top = int(np.abs(n).max())
		m_eff = int(m[sig].max()) if np.any(sig) else 0
		n_eff = int(np.abs(n)[sig].max()) if np.any(sig) else 0
		amp_m = amp[m == m_eff].max()
		amp_n = amp[np.abs(n) == n_eff].max()
		padded_m = m_eff < m_top
		padded_n = n_eff < n_top
		print('')
		print('=========== VMEC boundary spectrum sufficiency ==========')
		print(' stored modes      : m<=%d, |n|<=%d' % (m_top, n_top))
		print(' last significant  : m=%d (amp=%.2e), |n|=%d (amp=%.2e)'
		      % (m_eff, amp_m, n_eff, amp_n))
		under_m = amp_m > warn_rel
		under_n = amp_n > warn_rel
		if not under_m and not under_n:
			print(' VERDICT: spectrum decays below %.0e by its highest '
			      'significant mode -> mpol/ntor look sufficient.'
			      % warn_rel)
		else:
			if under_m and padded_m:
				print(' VERDICT: prescribed BOUNDARY truncated at m=%d while '
				      'still at %.1e (> %.0e) -- harmonics stop before the '
				      'spectrum decays. Under-resolved INPUT: supply higher-m '
				      'RBC/ZBS and re-run.' % (m_eff, amp_m, warn_rel))
			elif under_m:
				print(' VERDICT: amplitude still %.1e at the top stored m=%d '
				      '-> raise MPOL in VMEC.' % (amp_m, m_top))
			if under_n and padded_n:
				print(' VERDICT: prescribed BOUNDARY truncated at |n|=%d while '
				      'still at %.1e (> %.0e). Under-resolved INPUT: supply '
				      'higher-n RBC/ZBS and re-run.'
				      % (n_eff, amp_n, warn_rel))
			elif under_n:
				print(' VERDICT: amplitude still %.1e at the top stored |n|=%d '
				      '-> raise NTOR in VMEC.' % (amp_n, n_top))
		print('=========================================================')
		if show:
			plt.show()
		return fig

	def wout_to_indata(self):
		"""Converts an wout to indata

		This routine sets the VMEC INDATA namelist via values from a
		VMEC wout file.
		"""
		import numpy as np
		indata = VMEC_INDATA()
		indata.read_indata('')
		#### setup indata
		indata.delt = 1.0
		indata.nstep = 200
		indata.ns_array = np.round(np.array([0.125,0.25,0.5,1.0])*float(self.ns)).astype(int)
		indata.niter_array = np.array([2000,4000,8000,20000])
		indata.ftol_array = np.array([1E-30,1E-30,1E-30,self.ftolv])
		indata.precon_type = 'none'
		indata.prec2d_threshold = 1.0E-19
		indata.lasym = self.lasym
		indata.nfp = self.nfp
		indata.mpol = int(np.max(self.xm)+1)
		indata.ntor = int(np.max(self.xn)/self.nfp)
		indata.ntheta = int(2*indata.mpol+6)
		if indata.ntor == 0: 
			indata.nzeta = 1
		else:
			indata.nzeta  = int(2*indata.ntor+4)
		indata.phiedge = float(self.phi[-1,0])
		indata.lfreeb  = self.lfreeb
		if indata.lfreeb:
			indata.extcur = self.extcur
		indata.nvacskip = 6
		indata.mgrid_file = self.mgrid_file.strip()
		indata.gamma = self.gamma
		indata.bloat = 1.0
		indata.ncurr = 1
		indata.curtor = self.itor
		indata.ai = np.squeeze(self.ai)
		indata.ac = np.squeeze(self.ac)
		indata.am = np.squeeze(self.am)
		indata.ai_aux_s = np.squeeze(self.ai_aux_s)
		indata.ai_aux_f = np.squeeze(self.ai_aux_f)
		indata.ac_aux_s = np.squeeze(self.ac_aux_s)
		indata.ac_aux_f = np.squeeze(self.ac_aux_f)
		indata.am_aux_s = np.squeeze(self.am_aux_s)
		indata.am_aux_f = np.squeeze(self.am_aux_f)
		indata.pmass_type = self.pmass_type.strip()
		indata.piota_type = self.piota_type.strip()
		indata.pcurr_type = self.pcurr_type.strip()
		indata.pres_scale = 1.0
		indata.update_indata()
		pvmec = self.presf[0,0]
		pindata = indata.pmass(0.0)/(np.pi*4E-7)
		indata.pres_scale = float(np.round(float(pvmec/pindata),decimals=4))
		i = 0
		for mn in range(self.mnmax):
			if (self.xm[mn] == 0):
				indata.raxis_cc[i] = self.rmnc[0,mn]
				indata.zaxis_cs[i] = self.zmns[0,mn]
				if indata.lasym:
					indata.raxis_cs[i] = self.rmns[0,mn]
					indata.zaxis_cc[i] = self.zmnc[0,mn]
				i = i + 1
			mdex = int(self.xm[mn,0])
			ndex = int(-self.xn[mn,0]/self.nfp+101)
			#print(self.xn[mn,0],self.xm[mn,0],mdex,ndex)
			#print(indata.rbc.shape)
			indata.rbc[mdex,ndex] = self.rmnc[-1,mn]
			indata.zbs[mdex,ndex] = self.zmns[-1,mn]
			if indata.lasym:
				indata.rbs[mdex,ndex] = self.rmns[-1,mn]
				indata.zbc[mdex,ndex] = self.zmnc[-1,mn]
		indata.update_indata()
		indata.write_indata('input.'+self.input_extension.strip()+'_new')

	def extrapSurface(self,surf=None,dist=0.1):
		"""Returns an extrapolated surface.
		This routine extrapolates a surface a given distance using the
		VMEC scaling for modes. The surface to extrapolate (default ns)
		and distance to extrapolate (default 0.1 [m]) are optional
		inputs.

		Parameters
		----------
		surf : int (optional)
			Surface to extrapolate (default: ns)
		dist : float (optional)
			Distance to extrapolate [m] (default 0.1)

		Returns
		----------
		rmnc : ndarray
			R cosine harmonics of extrapolated surface
		zmns : ndarray
			Z sine harmonics of extrapolated surface
		zmns : ndarray
			R sine harmonics of extrapolated surface
		rmnc : ndarray
			Z cosine harmonics of extrapolated surface
		"""
		import numpy as np
		# Handle the surface to use
		if surf:
			k=surf-1
		else:
			k=self.ns-1
		rho = np.sqrt(float(k)/(self.ns-1))
		# Extract surface and remove axis component
		rmnc = np.zeros((self.mnmax))
		zmns = np.zeros((self.mnmax))
		rmns = np.zeros((self.mnmax))
		zmnc = np.zeros((self.mnmax))
		for mn in range(self.mnmax):
			if self.xm[mn]==0:
				rmnc[mn] = self.rmnc[k,mn] - self.rmnc[0,mn]
				zmns[mn] = self.zmns[k,mn] - self.zmns[0,mn]
			else:
				rmnc[mn] = self.rmnc[k,mn]
				zmns[mn] = self.zmns[k,mn]
		if self.iasym == 1:
			zmnc = self.zmnc[k,:]
			rmns = self.rmns[k,:]
			for mn in range(self.mnmax):
				if self.xm[mn]==0:
					zmnc[mn] = zmnc[mn] - self.zmnc[0,mn]
					rmns[mn] = rmns[mn] - self.rmns[0,mn]
		# Scale by a factor
		scale = (self.aminor+dist)/self.aminor
		scale = scale*scale
		scalemn = np.squeeze(np.where(self.xm%2==1, rho*scale, scale))
		rmnc = rmnc * scalemn
		zmns = zmns * scalemn
		if self.iasym == 1:
			zmnc = zmnc * scalemn
			rmns = rmns * scalemn
		# Add axis back in
		for mn in range(self.mnmax):
			if self.xm[mn]==0:
				rmnc[mn] = rmnc[mn] + self.rmnc[0,mn]
				zmns[mn] = zmns[mn] + self.zmns[0,mn]
		if self.iasym == 1:
			for mn in range(self.mnmax):
				if self.xm[mn]==0:
					zmnc[mn] = zmnc[mn] + self.zmnc[0,mn]
					rmns[mn] = rmns[mn] + self.rmns[0,mn]
		return rmnc, zmns, rmns, zmnc

	def offsetCurve(self, R, Z, distance=0.1):
		"""Returns points an offset distance from a curve
		The routine takes a set of points in R and Z and calculates a
		set of offset points.

		Parameters
		----------
		R : ndarray
			Array of points in R [m]
		Z : ndarray
			Array of points in Z [m]
		dist : float (optional)
			Distance to extrapolate [m] (default 0.1)

		Returns
		----------
		R : ndarray
			Offset points in R [m]
		Z : ndarray
			Offset points in Z [m]
		"""
		import numpy as np

		# Calculate the tangents
		dx = np.diff(R, append=R[0])
		dy = np.diff(Z, append=Z[0])

		# Calculate the normals
		lengths = np.sqrt(dx**2 + dy**2)
		normals_x = -dy / lengths
		normals_y = dx / lengths

		# Offset the points
		offset_x = R + distance * normals_x
		offset_y = Z + distance * normals_y
		return offset_x, offset_y

	def fitSurface(self,surf=None,dist=0.1):
		"""Returns Fourier Harmonics of a fitted surface
		This routine calculates a fit of Fourier coefficients to
		a supplied surface or a surface a uniform distance from the
		VMEC equilibrium boundary. If a surface is provided it must be
		provided as a set of ordered points x,y,z [3,nu,nv].

		Parameters
		----------
		surf : ndarray [3,nu,nv] (optional)
			Surface to fit (default: use dist)
		dist : float (optional)
			Distance to extrapolate [m] (default 0.1)

		Returns
		----------
		rmnc : ndarray
			R cosine harmonics of extrapolated surface
		zmns : ndarray
			Z sine harmonics of extrapolated surface
		zmns : ndarray
			R sine harmonics of extrapolated surface
		rmnc : ndarray
			Z cosine harmonics of extrapolated surface
		"""
		import numpy as np
		from scipy.optimize import minimize
		ns1 = self.ns-1
		if surf:
			theta  = surf[0]
			phi    = surf[1]
			boundr = surf[3]
			boundz = surf[4]
			nu     = len(theta)
			nv     = len(phi)
		else:
			nu = 64
			nv = 16
			theta = np.ndarray((nu,1))
			phi   = np.ndarray((nv,1))
			for j in range(nu): theta[j]=2.0*np.pi*j/float(nu)
			if self.iasym == 1:
				for j in range(nv):  phi[j] = 2.0*np.pi*j/float(nv-1)
			else:
				for j in range(nv):  phi[j] =    np.pi*j/float(nv-1)
			phi = phi / self.nfp
			r = self.cfunct(theta,phi,self.rmnc,self.xm,self.xn)
			z = self.sfunct(theta,phi,self.zmns,self.xm,self.xn)
			if self.iasym==1:
				r = r + self.sfunct(theta,phi,self.rmns,self.xm,self.xn)
				z = z + self.cfunct(theta,phi,self.zmnc,self.xm,self.xn)
			boundr = np.squeeze(r[ns1,:,:])
			boundz = np.squeeze(z[ns1,:,:])
			for v in range(nv):
				x = boundr[:,v]
				y = boundz[:,v]
				x,y = self.offsetCurve(x,y,dist)
				boundr[:,v] = x
				boundz[:,v] = y
		opts = (nu,nv,self.xm,self.xn,theta,phi,boundr,boundz)
		self.fitFactor = (1.0+np.squeeze(self.xm))
		r_temp = np.squeeze(self.rmnc[ns1,:])*self.fitFactor
		z_temp = np.delete(self.zmns[ns1,:]*self.fitFactor,self.mn00)
		x0 = np.concatenate((r_temp,z_temp))
		if self.iasym == 1:
			r1_temp = np.delete(self.rmns[ns1,:]*self.fitFactor,self.mn00)
			z1_temp = np.squeeze(self.zmnc[ns1,:],self.mn00)*self.fitFactor
			x0 = np.concatenate((r_temp,z_temp,r1_temp,z1_temp))
		self.Nfeval = 0
		self.Rfit = boundr
		self.Zfit = boundz
		res = minimize(self.fit_func, x0, method='CG',
               args=opts, options={'disp': True},
               callback=self.callbackF,tol=1.0E-1)
		xf = res.x
		i1 = 0; i2 = i1+self.mnmax
		rmnc = np.broadcast_to(xf[i1:i2],(1,self.mnmax))/self.fitFactor
		i1 = i2; i2 = i1+self.mnmax-1
		xtemp = xf[i1:i2]
		zmns = np.broadcast_to(np.insert(xtemp,self.mn00,0.0),(1,self.mnmax))/self.fitFactor
		if self.iasym==1:
			i1 = i2; i2 = i1+self.mnmax-1
			xtemp = xf[i1:i2]
			rmns = np.broadcast_to(np.insert(xtemp,self.mn00,0.0),(1,self.mnmax))/self.fitFactor
			i1 = i2; i2 = i1+self.mnmax
			zmnc = np.broadcast_to(xf[i1:i2],(1,self.mnmax))/self.fitFactor
		else:
			rmns = np.zeros((self.mnmax))
			zmnc = np.zeros((self.mnmax))
		return np.squeeze(rmnc),np.squeeze(zmns),np.squeeze(rmns),np.squeeze(zmnc)

	def fit_func(self,x,*args):
		import numpy as np
		nu = args[0]
		nv = args[1]
		xm = args[2]
		xn = args[3]
		theta = args[4]
		phi = args[5]
		boundr = args[6]
		boundz = args[7]
		mnmax = xm.shape[0]
		i1 = 0; i2 = i1+mnmax
		rmnc = np.broadcast_to(x[i1:i2],(1,mnmax))/self.fitFactor
		i1 = i2; i2 = i1+mnmax-1
		xtemp = x[i1:i2]
		zmns = np.broadcast_to(np.insert(xtemp,self.mn00,0.0),(1,mnmax))/self.fitFactor
		r = self.cfunct(theta,phi,rmnc,xm,xn)
		z = self.sfunct(theta,phi,zmns,xm,xn)
		if x.shape[0] > 2*mnmax:
			i1 = i2; i2 = i1+mnmax-1
			xtemp = x[i1:i2]
			rmns = np.broadcast_to(np.insert(xtemp,self.mn00,0.0),(1,mnmax))/self.fitFactor
			i1 = i2; i2 = i1+mnmax
			zmnc = np.broadcast_to(x[i1:i2],(1,mnmax))/self.fitFactor
			r = r + self.sfunct(theta,phi,rmns,xm,xn)
			z = z + self.cfunct(theta,phi,zmnc,xm,xn)
		# Calc distance
		d = 0
		for u in range(nu):
			for v in range(nv):
				dr = boundr[u,v] - np.squeeze(r[0,:,v])
				dz = boundz[u,v] - np.squeeze(z[0,:,v])
				dl2 = dr*dr + dz*dz
				d = d + min(dl2)
		return d
		
	def callbackF(self,intermediate_result):
		print(f'ITER: {self.Nfeval} -- dval: {intermediate_result.fun}')
		self.Nfeval += 1

	def callbackF_plot(self,Xi):
		import numpy as np
		import matplotlib.pyplot as pyplot
		mnmax = self.mnmax
		nu = 32
		nv = 3
		theta = np.ndarray((nu,1))
		phi   = np.ndarray((nv,1))
		for j in range(nu): theta[j]=2.0*np.pi*j/float(nu-1)
		for j in range(nv):  phi[j] =    np.pi*j/float(nv-1)
		i1 = 0; i2 = i1+mnmax
		rmnc = np.broadcast_to(Xi[i1:i2],(1,mnmax))/self.fitFactor
		i1 = i2; i2 = i1+mnmax
		xtemp = Xi[i1:i2]
		zmns = np.broadcast_to(np.insert(xtemp,self.mn00,0.0),(1,mnmax))/self.fitFactor
		r = self.cfunct(theta,phi,rmnc,self.xm,self.xn/self.nfp)
		z = self.sfunct(theta,phi,zmns,self.xm,self.xn/self.nfp)
		px = 1/pyplot.rcParams['figure.dpi']
		fig,ax = pyplot.subplots(1,1,figsize=(1024*px,768*px))
		ax.plot(self.Rfit[:,0],self.Zfit[:,0],'ko')
		ax.plot(self.Rfit[:,-1],self.Zfit[:,-1],'ko')
		ax.plot(r[0,:,0],z[0,:,0],'r')
		ax.plot(r[0,:,1],z[0,:,1],'g')
		ax.plot(r[0,:,2],z[0,:,2],'b')
		pyplot.show(block=False)
		pyplot.pause(0.1)
		print('{0:4d}   {1: 3.6f}   {2: 3.6f}   {3: 3.6f}'.format(self.Nfeval, Xi[0], Xi[1], Xi[2]))
		self.Nfeval += 1
		pyplot.close(fig)
  
	def get_RZ_coordinates(self,phi,theta):
		"""This routine returns the (R,Z) positions of all the flux surfaces 
  		at given phi and theta. phi and theta can be arrays and the returned 
    	positions have dimension self.ns x Ntheta x Nzeta

		Parameters
		----------
		phi : float or 1D array
			cylindrical toroidal angle at which R,Z are computed
		theta_arr : flot or 1D array
  			poloidal angle at which R,Z are computed

		Returns
		----------
		R : ndarray (self.ns x Ntheta x Nzeta)
			R coordinate of flux surface
		Z : ndarray (self.ns x Ntheta x Nzeta)
			Z coordinate of flux surface
		"""
		import numpy as np
		phi = np.atleast_1d(phi)
		phi = phi.reshape(-1,1) #nd array
		theta = np.atleast_1d(theta)
		theta = theta.reshape(-1,1) # nd array
		R = self.cfunct(theta,phi,self.rmnc,self.xm,self.xn)
		Z = self.sfunct(theta,phi,self.zmns,self.xm,self.xn)
		if self.iasym==1:
			R += self.sfunct(theta,phi,self.rmns,self.xm,self.xn)
			Z += self.cfunct(theta,phi,self.zmnc,self.xm,self.xn)
        
		return R,Z

	def get_rho_vs_straight_path(self,theta,phi,target_point=None,make_plot=False,ax=None):
		"""Return rho along a straight path from the LCFS through a target point.

		The path starts on the LCFS at VMEC poloidal angle ``theta`` and
		cylindrical toroidal angle ``phi`` (both in radians). It passes through
		``target_point=[R,Z]`` in meters at the same phi and continues to the
		first LCFS exit. If target_point is None, use the magnetic axis.
		The target sets the direction, not the end of the path.

		Parameters
		----------
		theta, phi : float
			Poloidal launch angle and cylindrical toroidal angle in radians.
		target_point : array-like of shape (2,), optional
			Target coordinates [R,Z] in meters. Defaults to the magnetic axis.
		make_plot : bool, optional
			Show flux surfaces and rho along the chord in a new two-panel
			figure when ax is None. Defaults to False.
		ax : matplotlib.axes.Axes, optional
			Draw flux surfaces and the straight chord on this axes, regardless
			of make_plot, with the legend outside its right edge. No figure is
			created and plt.show() is not called; the caller controls layout
			and display.

		Returns
		-------
		rho_vs_chord : scipy.interpolate.interp1d
			Piecewise-linear rho = sqrt(s) as a function of distance in meters
			from LCFS entry. Its ``x`` knots include entry (0), flux-surface
			crossings and exit (``x[-1]``). Evaluation outside the
			plasma chord raises ValueError.
		"""
		import numpy as np
		from scipy.interpolate import interp1d, LinearNDInterpolator
		from scipy.optimize import brentq

		if not np.isscalar(theta) or not np.isscalar(phi) or not np.all(np.isfinite([theta,phi])):
			raise ValueError('theta and phi must be finite scalar angles in radians')
		if self.ns < 2:
			raise ValueError('At least two VMEC flux surfaces are required')
		theta = float(theta) % (2.0*np.pi)
		phi = float(phi)
		R,Z = self.get_RZ_coordinates(phi,theta)
		launch = np.array([R[-1,0,0],Z[-1,0,0]])
		axis = np.array([R[0,0,0],Z[0,0,0]])
		axis_chord = np.linalg.norm(axis-launch)
		if not np.isfinite(axis_chord) or axis_chord <= 0:
			raise ValueError('The LCFS launch point must differ from the magnetic axis')
		target = axis if target_point is None else np.asarray(target_point,dtype=float)
		if target.shape != (2,) or not np.all(np.isfinite(target)):
			raise ValueError('target_point must contain two finite coordinates [R,Z] in meters')
		target_distance = np.linalg.norm(target-launch)
		if target_distance <= 0:
			raise ValueError('target_point must differ from the LCFS launch point')
		direction = (target-launch)/target_distance
		normal = np.array([-direction[1],direction[0]])

		# Bracket intersections on each flux surface, then refine on its
		# Fourier representation rather than approximating it by a polygon.
		ntheta = max(720,16*int(np.max(np.abs(self.xm))))
		angles = np.linspace(theta,theta+2.0*np.pi,ntheta+1)
		R,Z = self.get_RZ_coordinates(phi,angles)
		side = (R[:,:,0]-launch[0])*normal[0] + (Z[:,:,0]-launch[1])*normal[1]
		tol = 1.0e-10*axis_chord
		phi_grid = np.array([[phi]])

		def surface_point(i,angle):
			angle_grid = np.array([[angle]])
			r = self.cfunct(angle_grid,phi_grid,self.rmnc[i:i+1],self.xm,self.xn)
			z = self.sfunct(angle_grid,phi_grid,self.zmns[i:i+1],self.xm,self.xn)
			if self.iasym == 1:
				r += self.sfunct(angle_grid,phi_grid,self.rmns[i:i+1],self.xm,self.xn)
				z += self.cfunct(angle_grid,phi_grid,self.zmnc[i:i+1],self.xm,self.xn)
			return np.array([r[0,0,0],z[0,0,0]])

		# Check the local inward direction, also for non-convex cross sections.
		r_boundary,z_boundary = R[-1,:,0],Z[-1,:,0]
		area = np.sum(r_boundary[:-1]*z_boundary[1:]-r_boundary[1:]*z_boundary[:-1])
		tangent = surface_point(self.ns-1,theta+1e-5)-surface_point(self.ns-1,theta-1e-5)
		inward = np.sign(area)*np.array([-tangent[1],tangent[0]])
		if np.dot(direction,inward) <= 0:
			raise ValueError('target_point must direct the path into the LCFS')

		chords = [0.0]
		rhos = [1.0]
		axis_on_path = abs(np.dot(axis-launch,normal)) <= tol
		axis_projection = float(np.dot(axis-launch,direction))
		if axis_on_path and axis_projection > tol:
			chords.append(axis_projection)
			rhos.append(0.0)
		exits = []
		for i in range(1,self.ns):
			roots = list(angles[np.abs(side[i]) <= tol])
			crossings = ((side[i,:-1]*side[i,1:] < 0)
				& (np.abs(side[i,:-1]) > tol) & (np.abs(side[i,1:]) > tol))
			for j in np.flatnonzero(crossings):
				root = brentq(lambda angle: np.dot(surface_point(i,angle)-launch,normal),
					angles[j],angles[j+1])
				roots.append(root)
			for root in roots:
				chord = float(np.dot(surface_point(i,root)-launch,direction))
				if chord > tol:
					chords.append(chord)
					rhos.append(np.sqrt(i/(self.ns-1)))
					if i == self.ns-1:
						exits.append(chord)
		if not exits:
			raise ValueError('Could not find the LCFS exit along the straight path')
		chord_exit = min(exits)
		# For a chord missing the axis, surface crossings alone do not resolve
		# closest approach. Sample rho on the chord using the R,Z surface mesh
		# (at most half-degree poloidal spacing), retaining exact crossings too.
		if not axis_on_path:
			points = np.column_stack((R[:,:,0].ravel(),Z[:,:,0].ravel()))
			rho_grid = np.broadcast_to(np.sqrt(np.linspace(0,1,self.ns))[:,None],R.shape[:2])
			points = np.vstack((points,launch,launch+chord_exit*direction))
			values = np.r_[rho_grid.ravel(),1.0,1.0]
			rho_RZ = LinearNDInterpolator(points,values)
			samples = np.linspace(0.0,chord_exit,2000)[1:-1]
			rho_samples = rho_RZ(launch[None,:]+samples[:,None]*direction)
			if not np.all(np.isfinite(rho_samples)):
				raise ValueError('Could not interpolate flux radius along the straight path')
			chords.extend(samples)
			rhos.extend(rho_samples)
		# Retain only the first continuous passage through the plasma; strongly
		# concave boundaries can intersect an axis-aimed line more than twice.
		order = np.argsort(chords)
		chords = np.asarray(chords)[order]
		rhos = np.asarray(rhos)[order]
		keep = (chords <= chord_exit) & np.r_[True,np.diff(chords) > tol]
		rho_vs_chord = interp1d(chords[keep],rhos[keep],kind='linear',bounds_error=True,
			assume_sorted=True)
		standalone_plot = make_plot and ax is None
		if make_plot or ax is not None:
			if standalone_plot:
				import matplotlib.pyplot as plt

				fig,(ax,ax_rho) = plt.subplots(1,2,figsize=(11,5))
			for i in np.unique(np.linspace(1,self.ns-2,min(10,self.ns-2),dtype=int)):
				ax.plot(R[i,:,0],Z[i,:,0],color='0.7',linewidth=0.8)
			ax.plot(R[-1,:,0],Z[-1,:,0],color='k',linewidth=2.5,label='LCFS')
			path = np.vstack((launch,launch+chord_exit*direction))
			ax.plot(path[:,0],path[:,1],color='tab:red',linewidth=1.5,label='Straight chord')
			ax.plot(launch[0],launch[1],'o',color='tab:red',markersize=10,label='Start')
			if target_distance <= chord_exit:
				ax.plot(target[0],target[1],'x',color='tab:blue',label='Target')
			ax.set(xlabel='R [m]',ylabel='Z [m]',
				title=(fr'$\phi$ = {phi*180/np.pi:.2f}$^{{\circ}}$, '
					fr'$\theta$ = {theta*180/np.pi:.2f}$^{{\circ}}$'))
			ax.set_aspect('equal',adjustable='box')
			if standalone_plot:
				ax_rho.plot(rho_vs_chord.x,rho_vs_chord.y,color='tab:red',linewidth=1.5)
				ax_rho.set(xlabel='Chord [m]',ylabel=r'$\rho$',title='Flux radius along chord',
					xlim=(0,chord_exit),ylim=(0,1.05))
				ax_rho.grid(True,alpha=0.3)
				handles,labels = ax.get_legend_handles_labels()
				fig.legend(handles,labels,loc='lower center',bbox_to_anchor=(0.5,0.01),ncol=4)
				fig.tight_layout(rect=(0,0.1,1,1))
				plt.show()
			else:
				ax.legend(loc='center left',bbox_to_anchor=(1.02,0.5))
		return rho_vs_chord

	def get_triangulation(self,phi,s_input=None,f_input=None):
		"""This routine returns a matplotlib triangulation for all the flux surfaces
		at cylindrical toroidal angle phi. The triangulation is computed using a poloidal
		discretization of 1 degree
  		The triangulation can be used to make contour plots with the VMEC flux surface 
    	unstructured grid. 
    	If the flux quantity f_input is to be contour ploted and is initially given 
		at the s_input (normalized flux) grid, this routine interpolates f_input at 
  		VMEC s-grid and returns f with the length Ntheta x self.ns, ready to be plotted
		with the triangulation.
  
		Example. If fi is a flux-surface quantity evaluated at the s grid, then:
		triangulation, f_output = get_triangulation(0.0,s,fi)
		plt.tricontourf(triangulation, f_output)
  
		Parameters
		----------
		phi : float
			cylindrical toroidal angle at which R,Z are computed
		s_input: 1D array (optional)
			grid at which f is given
		f_input: 1D array (optional)
			flux=surface quantity evauated at s_input

		Returns
		----------
		triang : matplotlip triangulation class
		f_output (optional) : f_input quantity interpolated at VMEC grid
		"""
		import numpy as np
		import matplotlib.tri as tri
		import matplotlib.path
  
		if(f_input is not None and s_input is None):
			raise ValueError('f_input has been given but s_input no!')
		elif(f_input is None and s_input is not None):
			raise Warning('s_input has been given, but there isno f_input. Only triangulation is computed...')

		theta = np.ndarray((360,1))
		for j in range(360): theta[j]=2.0*np.pi*j/360.0
		Ntheta = len(theta)
  
		# Get R,Z coordinates of all flux surfaces
		R,Z = self.get_RZ_coordinates(phi,theta)
		
  		# Make triangulation
		triangulation = tri.Triangulation(R.ravel(),Z.ravel())
		# Mask triangles outside the LCFS
		LCFS = matplotlib.path.Path(np.column_stack((R[-1,:], Z[-1,:])))
		triangles = triangulation.triangles
		xc = R.ravel()[triangles].mean(axis=1) # centroids
		yc = Z.ravel()[triangles].mean(axis=1)
		mask = ~LCFS.contains_points(np.column_stack((xc, yc)))
		triangulation.set_mask(mask)

		if(s_input is not None and f_input is not None):
			# Interpolate f_input at VMEC s-grid
			s_VMEC = np.linspace(0,1,self.ns)
			f_output = np.interp(s_VMEC,s_input,f_input)
			# Reshape f_output to have the length Nsurfaces X Ntheta
			f_output = np.broadcast_to(f_output[:,None],(self.ns,Ntheta))
			f_output = f_output.reshape(self.ns*Ntheta)
			return triangulation, f_output
		else:
			return triangulation
# VMEC INDATA Class
class VMEC_INDATA():
	"""Class for working with VMEC equilibria

	"""
	def __init__(self, parent=None):
		self.nfp = None
		self.libStell = LIBSTELL()

	def read_indata(self,filename):
		"""Reads INDATA namelist from a file

		This routine wrappers the vmec_input module reading routine.
		Parameters
		----------
		filename : string
			Input file name with INDATA namelist
		"""
		indata_dict = self.libStell.read_indata(filename)
		for key in indata_dict:
			setattr(self, key, indata_dict[key])
		# generate helpers
		#print(self.rbc.shape)

	def update_indata(self):
		"""Update indata on the Fortran side of memory

		This routine updates the fortran side of memory with any
		changes made to the class.
		"""
		out_dict = vars(self)
		self.libStell.update_module('vmec_input_',out_dict)

	def write_indata(self,filename):
		"""Writes INDATA namelist to a file

		This routine wrappers the vmec_input module writing routine.
		Parameters
		----------
		filename : string
			Input file name to write INDATA namelist to
		"""
		#print(self.__dict__)
		out_dict = vars(self)
		#del out_dict['libStell']
		#print(d(self))
		self.libStell.write_indata(filename,out_dict)

	def pmass(self,x):
		"""Wrapper to the PMASS function

		This routine wrappers the PMASS function which
		returns the mass(s) pressure function.

		Parameters
		----------
		s : real
			Value of normalized toroidal flux
		Returns
		-------
		val : real
			Value of mass(s)
		"""
		return self.libStell.pmass(x)

	def piota(self,x):
		"""Wrapper to the PIOTA function

		This routine wrappers the PIOTA function which
		returns the iota(s) function.

		Parameters
		----------
		s : real
			Value of normalized toroidal flux
		Returns
		-------
		val : real
			Value of iota
		"""
		return self.libStell.piota(x)

	def pcurr(self,x):
		"""Wrapper to the PCURR function

		This routine wrappers the PCURR function which
		returns the current profile.

		Parameters
		----------
		s : real
			Value of normalized toroidal flux
		Returns
		-------
		val : real
			Value of current profile
		"""
		return self.libStell.pcurr(x)

	def calcVolume(self):
		"""Calculate total volume

		The routine computes the total volume based on the boundary
		shape.

		Returns
		-------
		volume : real
			Total equilibrium volume [m^3]
		"""
		return self.libStell.indataVolume()

	def calcArea(self):
		"""Calculate cross sectional area

		The routine computes the cross sectional area based on the 
		boundary shape.

		Returns
		-------
		area : real
			Average cross sectional area [m^2]
		"""
		return self.libStell.indataArea()

	def initAxisMean(self):
		"""Initiazlize the axis using a mean method

		The routine initializes the axis using a mean method.

		"""
		rzaxis_dict = self.libStell.indataInitAxisMean()
		for key in rzaxis_dict:
			setattr(self, key, rzaxis_dict[key])
		return 

	def initAxisMidpoint(self):
		"""Initiazlize the axis using a midpoint method

		The routine initializes the axis using a midpoint method.

		"""
		rzaxis_dict = self.libStell.indataInitAxisMidpoint()
		for key in rzaxis_dict:
			setattr(self, key, rzaxis_dict[key])
		return 



# Main routine
if __name__=="__main__":
	import sys
	sys.exit(0)

# Can a stable liquid bridge between two balls have a handle?

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)\
Equal proposers. Research note for review, 19 December 2026 UTC.

## 1. The question

Two fixed, disjoint unit balls have centers $c_\pm=\pm a k$, where $a>1$ and $k$ is the upward unit vector. Neglect gravity, take surface tension one and impose a right contact angle. A bounded connected liquid region of positive volume lies outside both balls. Its boundary consists of:

- a compact connected orientable embedded free surface $\Sigma$, real analytic up to the boundary, with precisely two boundary curves $\Gamma_\pm$;
- a closed wetted disk $D_i$ on each ball with $\partial D_i=\Gamma_i$. Each disk is geodesically convex with strictly positive inward geodesic curvature of its rim. It lies in the open hemisphere facing the other center and contains the nearest pole in its interior.

The free surface touches the solids only along the indicated rims, orthogonally. The boundary pieces meet only as stated. Write $N$ for the outward normal of the liquid on $\Sigma$, $A=dN$, $H=\tfrac12\operatorname{tr}A$ and $K=\det A$. Require $H$ constant (Young--Laplace equilibrium). Call the bridge stable if
$$
 Q(f)=\int_\Sigma (|\nabla f|^2-|A|^2 f^2)\,dS
       +\int_{\partial\Sigma} f^2\,dl\ \ge 0
 \quad\text{for every real } f\in H^1(\Sigma),\quad \int_\Sigma f\,dS=0.
$$

**Does such a stable bridge exist with genus one?** Both separation and liquid volume can be chosen. This means a torus with two open disks removed, not the familiar surface of revolution with a narrowed waist. We impose no symmetry and do not pin the contact lines. Disk convexity and the pole conditions select the base equilibrium, not the test functions.

\newpage

## 2. Results and physical conventions

Let $L=|\Gamma_+|+|\Gamma_-|$ and $W=H^2|\Sigma|$. Use the unit solid radius throughout. Here are partial results for review:

1. For every stable bridge in this class, the genus $g$ is **zero or one**. At genus one,
   $$
       L<W<2\pi+3L/4,\qquad
       4\pi\le\int_\Sigma\max(-K,0)\,dS<6\pi-L/4 .
   $$
2. A stable genus-one bridge cannot have **any nonidentity rotational symmetry about the centers' line**, even a half-turn. Each rim must be noncircular. Together the two rim height functions have at most eight stationary points, counted with derivative multiplicity.
3. At genus zero every stable bridge here is spherical or a surface of revolution about that line. We give a family of annular controls that passes from strict stability to instability through a sphere. The sphere has two neutral directions.

These do not decide existence at genus one.

For $X\in D_i$ let $w_i=X-c_i$. On the solid the liquid's outer normal is $-w_i$. The outward unit conormal $\eta$ of the free surface is also $-w_i$ on $\Gamma_i$: the surface continues into the exterior along $w_i$. In particular the positive boundary penalty is essential. Compare Vogel [1, (1–2), (1–3)] and the exterior sign in Mazet and Mendes [2]. One can also read off the Robin operator by differentiating $N\cdot w_i=0$ under a normal displacement $fN$ tangent to the support at the rim:
$$
           Bf=\partial_\eta f+f.
$$
This note studies nonnegativity of the constrained second variation. It does not infer a nonlinear energy minimum from a zero eigenvalue.

\newpage

## 3. How much positive curvature is unavoidable?

For a single wetted disk, viewed on the unit sphere centered at zero, put
$$
       P_i=\{p\in S^2:p\cdot w\le0\text{ for every }w\in D_i-c_i\}.
$$
Then $|P_i|=2\pi-|\Gamma_i|$. Here and below, sphere areas refer to the unit sphere. To see this directly, parametrize the rim by arclength $l$, write $T=w'(l)$, $n=w\times T$ and sweep the great circles of directions
$$
       p=\cos t\,T+\sin t\,n,\qquad 0\le t<2\pi .
$$
The absolute area Jacobian is $|\cos t|$: $p_l\cdot w=-p\cdot T$, and $p_t$ is unit and perpendicular to $w,p$. The area with multiplicity is $4|\Gamma_i|$. Almost every great circle cutting the disk interior crosses the rim twice by convexity in a hemisphere. Tangencies are negligible. Directions not cutting it comprise the two opposite polar sets, of equal area and disjoint since the disk has interior. This proves the formula; in particular $0<L<4\pi$.

Now maximize $p\cdot X$ over the closed liquid. A maximum in the relative interior of a wetted disk is impossible: the outward direction would be $-w_i$, a strict minimum along the sphere. At a rim maximum, the feasible tangent $w_i$ gives $p\cdot w_i\le0$. Since the **whole disk** is in the closure, its other radial vectors have no larger dot product. Thus $p\in P_i$.

Outside $P_+\cup P_-$, a maximum lies in the interior of $\Sigma$ with $N=p$ and $A$ positive semidefinite. Omitting critical values of the Gauss map leaves $K>0$ there, so also $H>0$. The area formula gives
$$
       W\ \ge\ \int_\Sigma K_+\,dS\ \ge\
       4\pi-|P_+|-|P_-|=L,\qquad K_\pm=\max(\pm K,0).
$$
Here $H^2\ge K_+$ pointwise. Equality $W=L$ forces total umbilicity by $H>0$ and continuity, hence a sphere piece, of genus zero.

\newpage

## 4. A conformal upper bound and the missing case

The inward conormal is $w_i$. The rim acceleration has dot product $-1$ with $w_i$, so its geodesic curvature on $\Sigma$ in Gauss--Bonnet is $-1$. With two boundary components $\chi=-2g$, giving
$$
       \int_\Sigma K\,dS=L-4\pi g,\qquad
       \int_\Sigma |A|^2\,dS=4W-2L+8\pi g .
$$
Fill both boundary circles by abstract disks and extend the metric smoothly. For example use smooth extensions in boundary charts, patched by a partition of unity, and interpolate with positive metrics on the rest of the disks. This gives a closed Riemann surface of genus $g$. It is not a smooth gluing to the physical solid faces.

By the classical pencil bound [3, §3, discussion following Remark 3.4], there is a nonconstant meromorphic map to the unit sphere of degree at most $d=\lfloor(g+3)/2\rfloor$. Postcompose so that the three coordinates of the resulting map $\Phi$ have zero means on $\Sigma$ alone. Indeed the image of the normalized area measure of $\Sigma$ has no atoms. For $|v|<1$, average
$$
      p\longmapsto v+(1-|v|^2)\frac{p+v}{|p+v|^2}
$$
against that measure. These are conformal automorphisms; the average extends to the identity at $|v|=1$ by bounded convergence. It must vanish somewhere by no retraction (Hersch balancing).

Adding the three stability tests gives
$$
  4W+8\pi g-3L\ \le\ \int_\Sigma |d\Phi|^2\,dS\ <\ 8\pi d .
$$
Conformal energy on the closed surface is twice area with multiplicity, and each omitted disk has positive energy. Thus $8\pi g+L<8\pi d$, impossible for $g\ge2$. At $g=1$ the bounds of §2 follow using $\int K_-=\int K_+-L+4\pi$. This argument has no sign reserve to eliminate the last genus: $2\pi-L/4>0$.

\newpage

## 5. A test involving the separation

The two rims lie at opposite signs of height. For any interior point $y$ of $\Sigma$, define
$$
 T_i(y)=(|y-c_i|^2-1)\int_{\Gamma_i}\frac{dl}{|X-y|^2}.
$$
Every stable genus-one example would have to satisfy
$$
     T_+(y)+T_-(y)>2\pi+L/4,\qquad
     L>\frac{8\pi(a-1)}{3a+5}.
$$
These tests do not require curvatures at all points of a proposed mesh.

Indeed let $Y=(X-y)/|X-y|^2$, $b=Y\cdot N$. Then $\operatorname{div}_\Sigma Y=2b^2$ and $\operatorname{div}_\Sigma Y^\top=2b^2-2Hb$. Excise a small intrinsic disk around $y$. The inner boundary contributes $-2\pi$ in the limit by smoothness and embeddedness, and $b$ stays bounded there. Completing the square yields
$$
 \begin{aligned}
 \int_\Sigma(H-2b)^2\,dS
      &=W-4\pi+2\int_{\partial\Sigma}Y\cdot\eta\,dl\\
      &=W-4\pi-L+T_+(y)+T_-(y).
 \end{aligned}
$$
The second identity uses $\eta=-w_i$ and expansion of the squared distance. Apply §4 to obtain the first strict test. For a point $y$ of zero height, $d_i=|y-c_i|\ge a$, so
$$
       T_i(y)\le\frac{d_i+1}{d_i-1}|\Gamma_i|
                  \le\frac{a+1}{a-1}|\Gamma_i| .
$$
This proves the second. As a sign check, for a sphere of radius $R$ with outward normal, $b=1/(2R)$ everywhere away from $y$ on it: the square vanishes.

\newpage

## 6. Counting zeros of an infinitesimal motion

Write $J=\Delta_\Sigma+|A|^2$ with $\Delta=\operatorname{div}\nabla$. A nonzero real analytic $v$ satisfying $Jv=0$ and $Bv=0$ on the rim has **at most two nodal domains** under stability. Here are details of the argument, related to [4, proof of Theorem 4.1].

On each nodal domain keep $v$ and extend by zero elsewhere. This is an $H^1$ function with quadratic form zero by the weak equation; distinct pieces are mutually orthogonal for the bilinear form of $Q$. With at least three domains take a nontrivial linear combination of two pieces with integral zero. By stability, its pairing with every zero-mean function vanishes (vary both signs). Thus it solves the weak Jacobi equation with a constant right side in the interior. It vanishes on a third domain, forcing the constant to vanish. Interior unique continuation gives a contradiction.

The analytic nodal graph, with the two boundary circles included, gives the following lower bound for the number $m$ of domains:
$$
       m\ge -2g+
          \sum_{x\ {\rm interior}}(j_x-1)
             +\tfrac12\sum_{x\ {\rm boundary}} j_x .
$$
The interior sum runs only over multiple zeros, of order $j_x$. An interior zero of order $j$ has $2j$ incident arcs. At the boundary the leading homogeneous harmonic term satisfies Neumann data by $Bv=0$, so it is a multiple of $\rho^j\cos(j\theta)$ in flattened orthonormal coordinates. Its trace has order $j$ and there are $j$ arcs in the open half-plane. These counts follow by dividing by $\rho^j$ and using the simple angular roots. Identically zero trace on an arc would force $v\equiv0$.

Compactness gives a finite graph; insert bivalent vertices as needed. Subtract its Euler characteristic from $\chi(\Sigma)$: each complementary region contributes at most one, and the graph's edges minus vertices are the sum of half the valence excesses over two. This also justifies cutting along the arcs in the truncation argument.

\newpage

## 7. Contact forces and the circular-rim test

Put
$$
      P_i^{\rm force}=\int_{\Gamma_i}\eta\,dl
                         +2H\int_{D_i}w_i\,dS .
$$
These vectors are opposite and parallel to $k$ (zero allowed). In fact for any infinitesimal Euclidean rigid motion $U=t+\omega\times X$,
$$
   \sum_i \left(
      \int_{\Gamma_i}U\cdot\eta\,dl+2H\int_{D_i}U\cdot w_i\,dS
   \right)=0.
$$
The surface divergence of $U$ vanishes, so the rim term is $-2H\int_\Sigma U\cdot N\,dS$. Apply ordinary divergence to the liquid. Both integrands on each support are unchanged by replacing $U$ by $U(c_i)$, since their normal vectors are radial. Translation and rotation give zero resultant and zero moment, as asserted.

Suppose one rim is a circle. The disk is a small spherical cap of angular radius $\beta<\pi/2$ about a direction $e$. Write $r=\sin\beta$, $c=\cos\beta$. Then
$$
       P_i^{\rm force}=2\pi r(Hr-c)e .
$$
At the rim $N$ points outward within the support sphere from the wet disk, and the parallel curvature for $A=dN$ is $c/r$. Indeed $w=ce+r e_r$ and $N=-re+c e_r$ with $e_r$ the radial unit vector perpendicular to $e$. The rim is a line of curvature: differentiating $N\cdot w=0$ along it gives $dN(T)\cdot w=0$.

If the force vanishes, the surface is umbilic all along the rim since $H=c/r$. The traceless second fundamental form of a CMC surface is the real part of a holomorphic quadratic differential by Codazzi. Vanishing on this arc implies it vanishes everywhere by boundary reflection in conformal coordinates and continuation. Thus $\Sigma$ is spherical. Otherwise $e$ is parallel to $k$, so the circle is coaxial.

\newpage

## 8. A surviving handle would break axial symmetry

Set $v=(k\times X)\cdot N$. Rigid rotation preserves both mean curvature and the walls, so $Jv=Bv=0$ in the respective interior and boundary equations. Indeed the normal linearization of $2H$ is $-Jv$, tangential derivatives of $H$ vanish, and the tangential part at the rim is along the rim. The integral of $v$ is zero by volume invariance. On either rim
$$
    v=k\cdot(w_i\times N)=\pm\frac{d}{dl}(k\cdot X).
$$
If $v$ vanishes throughout, the rotation field is tangent and preserves the compact surface including its rims. A connected embedded surface of revolution with two boundary orbits has genus zero: its orbit space is an interval with the two rims as ends (smooth axis points would also have to be ends).

Thus at genus one the function is nonzero. Neither rim can be coaxial by boundary uniqueness in §6; §7 then rules out every circle. The graph bound gives at most eight zeros in total on the rims with multiplicity. The height on each is nonconstant.

If the surface has a discrete rotational symmetry of order $n\ge2$ about the axis, each rim has at least $2n$ stationary points by the orbits of a maximum and a minimum. Hence $n\le2$; an irrational symmetry would imply continuous symmetry by closure.

For a half-turn the two rims supply at least eight zeros. In addition the involution has **two fixed interior points**. At any fixed point the axis is normal: the liquid side is preserved, hence so is its normal. Fixed points are isolated and locally the involution acts by a half-turn in the tangent plane. The quotient is orientable with two boundary circles, of some genus $g'$. Removing disks about the $b$ fixed points and using a double cover gives
$$
              -2=2(-2g')-b,\qquad b=2,\quad g'=0 .
$$
Here $v$ is invariant, vanishes at each fixed point, and has zero gradient there. The domain count is at least $-2+4+2=4$, impossible. This argument excludes no general asymmetric handle.

\newpage

## 9. What happens without a handle?

At genus zero use the standard conformal uniformization of a doubly connected surface as a flat cylinder with a conformal factor. Write the metric as $e^{2u}(ds^2+dt^2)$, with $s$ periodic and $t$ in an interval. The analytic boundaries give regular analytic coordinates there (equivalently extend by reflection in the double). The Hopf differential coefficient in this coordinate is holomorphic and real on both rims since they are curvature lines. The imaginary part vanishes by the maximum principle; the coefficient is a real constant up to normalization. Thus for a constant $c$ the principal curvatures are
$$
         \kappa_s=H+ce^{-2u},\qquad \kappa_t=H-ce^{-2u}.
$$
Gauss and the boundary geodesic curvature give
$$
 \Delta_0 u+H^2e^{2u}-c^2e^{-2u}=0,\qquad
       \partial_{\nu_0}u=-e^u,
$$
where the subscript denotes the flat cylinder and $\nu_0$ is its outward normal. Differentiation in $s$ shows $v=u_s$ solves $Jv=0$, $Bv=0$. The coefficient in the differentiated interior equation is $e^{2u}|A|^2$. Also $\int v\,dS=0$ by periodicity.

If $c=0$ we have a sphere. If $c\ne0$ and $v\not\equiv0$, the curvature $\kappa_s$ on each rim is nonconstant by §6, with derivative proportional to $v$ by a nowhere vanishing factor. It is the geodesic curvature of the rim on the unit support with the inward convention: the arclength acceleration dotted with $-N$ is $\kappa_s$.

Each such simple closed spherical curve has at least four vertices. One proof uses stereographic projection away from the curve and the planar four-vertex theorem [5]. Circles correspond to circles or lines, and order of contact is preserved locally. In either metric a vertex means contact through third derivatives with an osculating circle or line: in local normal coordinates the curvature gives the normal second derivative and its arclength derivative gives the remaining normal third-jet condition, by the Frenet equations. Thus the planar conclusion transfers.

\newpage

## 10. Axis and axial force for an annulus

In §9 there would be at least eight boundary zeros, hence at least four nodal domains at genus zero. This contradicts §6. Therefore $u_s=0$. Now shifting $s$ preserves both fundamental forms. By rigidity of immersions with prescribed first and second forms, each shift is realized by an orientation-preserving Euclidean motion (or match a frame and integrate on the universal cover). These motions preserve both centers since $c_i=X+\eta$ on each rim. They depend continuously on the shift and act transitively along each coordinate circle. This proves the axial symmetry assertion for the nonspherical case.

For clarity, on such a surface let $(r,z)$ be a generating curve parametrized by arclength from the lower to the upper rim. Put $p=z'$, so $N=p e_r-r'k$ by the wet-side convention at the lower rim. There are no axis points. Write $\kappa$ for the meridian curvature in our convention. Then
$$
  \kappa=2H-p/r,\qquad p'=\kappa r',\qquad
  F=rp-Hr^2=\text{constant}.
$$
At both ends $p=\sqrt{1-r^2}>0$ by the facing hemisphere and $\eta=-w_i$. In particular $k\cdot P_+^{\rm force}=2\pi F$. Translation perpendicular to the axis gives a Jacobi field $p\cos\phi$ with polar angle $\phi$; at both ends
$$
            \partial_\eta p+p=p-\kappa r=2F/r .
$$
Testing $p_+\cos\phi$ with $p_+=\max(p,0)$ in the weak identity for $p\cos\phi$ gives
$$
       Q(p_+\cos\phi)=2\pi F(p_{\rm lower}+p_{\rm upper}).
$$
The test has zero mean and truncation is permitted in $H^1$. Hence stability implies $F\ge0$; equality gives $\kappa=p/r=H$, a sphere. Spherical pieces, including ones not centered on the axis, have zero resultant on each support by §7. We use no criterion limited to axial perturbations.

\newpage

## 11. A continuous family of controls

Use a parameter $-1\le u\le1$, now unrelated to the conformal factor. Set
$$
  r_0=3/5,\quad p_0=4/5,\quad
  H=(8+u)/6,\quad F=-3u/50,\quad \alpha=\arcsin r_0 .
$$
On the upper half of the bridge take $0\le\theta\le\alpha$,
$$
 p=\cos\theta,\quad r=\frac{p+\sqrt{p^2-4HF}}{2H},\quad
 \kappa=H-F/r^2,\quad
 ds=\frac{d\theta}{\kappa},\quad dz=p\,ds,
$$
where $s$ now denotes signed arclength and $z(0)=0$. Reflect in $z=0$ and revolve. The terminal radius is $r_0$ since $Hr_0+F/r_0=p_0$. On $r\ge r_0$ the function $Hr+F/r$ has derivative $\kappa$ between $1$ and $5/3$, and at $r=43/50$ it exceeds one (check the two parameter endpoints). Thus $r_0\le r<43/50$ and the positive square-root branch is regular. We have $dr/ds=-\sin\theta$, $dz/ds=p$, with analytic continuation across the equator. These equations verify both curvatures and hence equilibrium.

Let $s_0,z_0$ be the terminal arclength and height. Place the top center at $a=z_0+p_0$. Then $z_0\ge3r_0/5$ and $a>1$. The terminal tangent is $(-r_0,p_0)$ in the meridian plane, precisely $-w_+$. Below that contact and above the equator the solid, where present, has cross-sectional radius smaller than $r_0$, whereas the free radius is larger. The reflected statement holds below. This constructs the required embedded boundary with a connected positive liquid volume and circular wetted caps.

The three examples below have **different separations and volumes**. Each variation test holds its own volume fixed.

\newpage

## 12. All perturbations of these controls

Fourier decomposition in $\phi$ diagonalizes the form. Only mode zero must have zero weighted mean, with weight $r\,ds$ on $[-s_0,s_0]$. Subtracting the unweighted average and applying the interval Poincaré inequality gives
$$
    \int r f^2\,ds\le\frac{43/50}{r_0}
                  \left(\frac{2s_0}{\pi}\right)^2\int r(f')^2\,ds.
$$
Indeed zero minimizes the weighted squared error over constant shifts. Also $|F|/r^2\le H/7$, so $s_0\le7\alpha/(6H)$ and $|A|^2\le2(1+1/49)H^2$. Dropping the positive rim term, the quotient $Q/\int f^2\,dS$ is bounded below in this mode by
$$
 H^2\left[\frac{r_0}{43/50}\left(\frac{3\pi}{7\alpha}\right)^2
                          -2(1+1/49)\right]>H^2.
$$
The bracket exceeds $1.0134$ by interval evaluation.

For either real mode-one amplitude $f$ use the positive bulk solution $p$. Substituting $f=p(f/p)$, integrating by parts and using §10 gives
$$
 \frac{Q(f\cos\phi)}{\pi}
  =\int r p^2 ((f/p)')^2\,ds+\sum_{\rm ends}\frac{2F}{p}f^2 .
$$
Mode $m>1$ adds $(m^2-1)\int f^2/r\,ds$ on the right. Thus for $u<0$ the form is positive for every nonzero admissible perturbation. At $u=0$ the only null directions are $p\cos\phi,p\sin\phi$ (the sphere has radius $3/4$, $a=5/4$). For $u>0$ the first of them, evaluated on the new meridian, gives $4\pi p_0 F<0$. Restricting to the axisymmetric mode would miss the instability throughout this last interval.

\newpage

## 13. Reproduction and a possible existence certificate

![](controls.png){width=100%}

Sections of actual **annuli**, with the solid balls cropped. The green liquid includes the axial segment in the gap. None of the three drawings represents a handle.

The file `verify.py` uses 180-bit ball arithmetic and integration in $x=\sin\theta$. There $dz=dx/\kappa$ and $ds=dx/(p\kappa)$. Integrate $\pi r^2\,dz$ on both halves and subtract two sphere caps of height $1-p_0$. The script also integrates the bulk quadratic form directly with $p'=-x\kappa$, checks the curvature integral and rejects eight corrupted control rows. For the endpoint examples $u=-1,+1$ the liquid volumes are approximately $1.69024046$ and $0.84822825$ respectively.

`audit.py` integrates the arclength equations backwards from the rim, stops at $r'=0$ and assembles linear finite elements, projecting the constant constraint out in mode zero. At 192 elements the lowest mode-one quotients are about $0.23455$, $0.0000067$, $-0.41831$. The middle exact zero illustrates why a finite spectrum is insufficient. There is also an independent area check using polar polygons of a nonsymmetric oval.

A positive answer needs an exact surface or validated existence near an approximate one, including embeddedness, the disks and genus. One could fix the axial rotation phase, bound the nonlinear residual and inverse in function spaces, and prove coercivity on the mean-zero space orthogonal to all certified null modes with a bound for the unresolved spectrum. One must account for the exact rotational zero mode in §8. A negative answer must exclude all separations and volumes without assuming a symmetry. The graph count permits two domains for $g=1$ even with eight simple rim zeros and no interior crossings; the cylinder coordinate of §9 is no longer available.

\newpage

## 14. Related results and scope

The question in §1 is newly posed here. Our references supply context and ingredients, not assertions that this exact question is open.

1. T. I. Vogel, [Convex, rotationally symmetric liquid bridges between spheres](https://doi.org/10.2140/pjm.2006.224.367), Pacific J. Math. 224 (2006), especially pp. 369–375. The Delaunay stability analysis uses rotational symmetry of the base surface. See also his [later work](https://doi.org/10.1007/s10986-018-9398-z) on Delaunay solutions.
2. L. Mazet and A. Mendes, [Free boundary minimal hypersurfaces outside of the ball](https://arxiv.org/abs/2206.08198v1), introduction and Proposition 3. This is the exterior sign but a single ball, minimal surfaces and conditions at infinity.
3. M. Karpukhin, [On the Yang--Yau inequality for the first Laplace eigenvalue](https://arxiv.org/abs/1902.03473v3), §3, for the classical degree bound. We use the elementary balancing argument in §4 of this note.
4. R. Souam, [Stable constant mean curvature surfaces with free boundary in slabs](https://arxiv.org/abs/1802.06848v3), especially Theorem 4.1 and its nodal argument. Two nonconcentric support spheres are not the parallel slices in that theorem.
5. A. Petrunin and S. Zamora Barrera, [Moon in a puddle and the four-vertex theorem](https://arxiv.org/abs/2107.08455v1), discussion and Theorem 2.
6. A. de Carvalho and R. Santos, [Topology and Dirichlet spectrum of free boundary minimal and CMC surfaces](https://arxiv.org/abs/2609.31304v1), Theorems 1.1–1.2. Their convex ambient boundary hypothesis has the opposite sign at our supports.
7. C. A. Toro Cardona, [Singly periodic minimal Wente torus with ends](https://arxiv.org/abs/2607.17379v1), introduction and Theorem C. Orthogonality to two spheres by itself does not encode our exterior liquid, $H>0$ and stability.
8. B. Rubinstein, [Stability of axisymmetric liquid bridges](https://arxiv.org/abs/1601.03018v1), and J. Q. Feng, [A study of pendular liquid bridge between two equal solid spheres](https://arxiv.org/abs/2501.08344v3). Perturbing an axisymmetric equilibrium by angular modes is different from allowing genus one for the equilibrium itself.

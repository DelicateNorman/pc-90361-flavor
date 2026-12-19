# Sharp density loss for fast flavor growth at half flux

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)

Physics Commons PC-90361 | 19 December 2026 | Full solution for review

**Theorem.** In the setting below, with no symmetry restriction on the angular measures or on the real wavevector,
$$
 \boxed{\displaystyle\lim_{M\to\infty}\sqrt M
 \left(\frac{\sqrt3}{2}-\Gamma_{1/2}(M)\right)
 =\frac{\sqrt{3(1+\sqrt3)}}{4}=0.7157230794\ldots .}
$$
The power of $M$ was obtained in the proposal [1]. Its symmetric trial gave an upper bound about $1.1872$ on the scaled loss. We find a different polarization: in one sector the mode approaches a constant, whereas in the other it takes two different values. We optimize a two-dimensional area cost against a sharp finite-wavevector cost. These are statements about linear temporal growth in the frozen collisionless model.

## 1. Normalization

Let $P,N$ be probabilities on $S^2$ with mean $a=f d$, $d=e_3$, $f=1/2$. Both are bounded by $M\,d\Omega/(4\pi)$, where $\Omega$ denotes solid angle. Put $G=P-N$. Take the supremum of $\gamma=\operatorname{Im}\omega>0$ over these probabilities, $k\in\mathbb R^3$, and nonzero $S\in L^2(P+N)$ satisfying
$$
 (k\cdot v-\omega)S(v)=U(v)^tJq,\qquad U(v)=(1,v)^t,\qquad
 J=\operatorname{diag}(1,-1,-1,-1),
$$
$$
 p=\int US\,dP,\qquad n=\int US\,dN,\qquad q=p-n .
$$
The empty supremum is zero. Equivalently
$$
 \det\left(I_4-\int\frac{UU^tJ}{k\cdot v-\omega}\,dG\right)=0. \tag{1}
$$
Indeed a null vector gives $S$ by division, with difference moment that very vector; we always use this continuous representative. For $k=0$ the signed second-moment matrix has only a real symmetric spatial block, so there is no growth. Write $K=|k|>0$, $e=k/K$, $u=e\cdot v$, $z=\omega/K$, $h=\operatorname{Re}z$, $b=e\cdot a$. Use subscripts $0,e,d$ for time and the indicated spatial components. Put $F(p)=p_0-fp_d$.

Testing by $\bar S$ separately and taking imaginary parts gives equal squared norms; normalize them to one. The real difference and integration without a test give
$$
 \gamma=\operatorname{Im}(p^*Jn),\qquad K\int u|S|^2\,dG=q^*Jq,\qquad
 p_e=zp_0+F(q)/K,\quad n_e=zn_0+F(q)/K. \tag{2}
$$
These are the identities of [1, §1]. The unrestricted ceiling follows from [2, Theorem 1]. We give the needed bounds below.

\newpage
## 2. Polar coordinates for the moments

Write $A=(1+f)/2=3/4$, $B=(1-f)/2=1/4$, $m_+=A,m_-=B$, $c=2\sqrt{AB}=\sqrt{1-f^2}$. With signs $j=\pm1$, define
$$
 l_j(v)=(1+jv_d)/2,\qquad X_j=\int l_jS\,dP/\sqrt{m_j},
 \qquad Y_j=\int l_jS\,dN/\sqrt{m_j}.
$$
Write $P_\perp,N_\perp$ for the spatial parts of $p,n$ perpendicular to $d$, and $L$ for the matrix interchanging the two coordinates. Thus $(p_0,p_d)^t=R X$ and similarly for $n$, where
$$
 R=\begin{pmatrix}\sqrt A&\sqrt B\\ \sqrt A&-\sqrt B\end{pmatrix},\qquad
 R^t\operatorname{diag}(1,-1)R=cL.
$$
The defects $E_P=1-|X|^2$, $E_N=1-|Y|^2$ satisfy
$$
 E_P=\sum_j\int l_j|S-X_j/\sqrt{m_j}|^2dP,\qquad
 |P_\perp|^2\le c^2 E_P. \tag{3}
$$
Indeed $c^2 |X|^2=c^2|p_0|^2+|p_d-fp_0|^2$, and centered Cauchy gives $|\mathbf p-ap_0|^2\le c^2(1-|p_0|^2)$, using bold for the spatial part. The formulas for $N$ use $Y$. Thus
$$
 \delta:=c-\gamma
 =\frac c2(E_P+E_N+|Y-iLX|^2)+\operatorname{Im}P_\perp^*N_\perp. \tag{4}
$$
The last term has magnitude at most $c^2(E_P+E_N)/2$. In particular $\delta\ge0$, and all three nonnegative terms inside parentheses are $O(\delta)$ since $c<1$.

Consider any sequence $M\to\infty$ with $\delta=O(\varepsilon)$, $\varepsilon=M^{-1/2}$. Extract subsequences so that
$$
 X\to(\alpha,\beta)^t,\quad |\alpha|^2+|\beta|^2=1,\quad
 Y\to i(\beta,\alpha)^t.
$$
Write $U_j^P,U_j^N$ for the limits of $X_j/\sqrt{m_j},Y_j/\sqrt{m_j}$ respectively. Call a sector varying if its two limiting values differ. At least one varies since $A\ne B$. In a varying sector (3) implies
$$
 \int (1-v_d^2)\,dP=O(\varepsilon), \tag{5}
$$
by completing the square in $S$ pointwise, leaving $l_+l_-|X_+/\sqrt A-X_-/\sqrt B|^2$. So the hemisphere masses tend to $m_j$, and $S$ there tends in mean square to $U_j^P$. In a constant sector (3) gives convergence in mean square to its single constant of modulus one. We always have $\sup|S|=O(1)$ by (1) and the moment bounds.

\newpage

## 3. Streaming scale and directional defects

First $K\to\infty$. Otherwise $\omega$ stays bounded along a subsequence by normalization and the mode equation. Take weak limits and pass to a mode by uniform convergence of the quotient defining $S$. If both sectors vary, they limit to the same two-point measure, impossible. If $P$ is constant, choose its phase to be one. Then $X\to(\sqrt A,\sqrt B)^t$ and the limiting fields $U(v)^tJp,U(v)^tJn$ are $1-fv_d,ic$ respectively. Thus $k\cdot v-\operatorname{Re}\omega$ equals $1-fv_d$ on $P$ and equals $-(1+fv_d)$ on the two poles of $N$ (where $S=i(1-fv_d)/c$). This contradicts the common mean. The reverse case follows by exchanging sectors, sending $(k,\omega,S)$ to $(-k,-\bar\omega,\bar S)$.

Set $\ell=e\cdot d$. At each pole some varying sector has nonzero limiting amplitude there, by the formulas for $X,Y$. On its hemisphere $\|(u-h)S\|_2=O(K^{-1})$, while replacing $u$ by $j\ell$ costs $O(\sqrt\varepsilon)$ in this norm by (5). Hence
$$
 |h|+|\ell|=O(\sqrt\varepsilon+K^{-1}). \tag{6}
$$
If $\alpha\beta\ne0$, both poles are active in a varying sector. There $|S|$ is bounded below outside a set of mass $O(\varepsilon)$ by (3), using $l_j\ge1/2$ on its hemisphere. Integrating $u-h$ then gives $|h-b|=O(\varepsilon+K^{-1})$.

We use the directional inequality of [1, §3], motivated by [3], keeping its full residual. For $P$ put $\eta=1$, for $N$ put $\eta=-1$ and replace $p,P$ below by $n,N$. Use $T$ for projections perpendicular to $e$ (distinct from $\perp$). Set
$$
 W=1+\eta u,\quad m=1+\eta b,\quad V=v_T/W,\quad V'=V-a_T/m,
 \quad S_0=(p_0+\eta p_e)/m,\quad D=\frac m{c^2}(\mathbf p_T-a_T S_0).
$$
Here $D$ is a vector. Define the scalar
$$
 \mathcal D_P=c^2\int W\left(
 |S-S_0-D\cdot V'|^2+|D|^2|V'|^2-|D\cdot V'|^2\right)dP. \tag{7}
$$
The last difference is a squared two-dimensional determinant in $e^\perp$. Since the measures have densities, the missing pole $W=0$ is null. We have $\int W V'=0$, $\int W|V'|^2=c^2/m$ with integration against the sector, from $|v_T|^2=1-u^2$. Expanding gives
$$
 \mathcal D_P=c^2\int W|S|^2dP-c^2|X|^2-|P_\perp|^2
 -\eta\big(2\operatorname{Re}\bar p_e F(p)-b\,p^*Jp\big). \tag{8}
$$

\newpage
## 4. Sharp cost at finite wavevector

We claim, writing $\rho=\varepsilon+K^{-1}$, that
$$
 \delta\ \ge\ \frac{\mathcal D_P+\mathcal D_N}{2c}
                   +\frac cK+o(\rho). \tag{9}
$$
For the calculation put
$$
 Z=\bar p_0 F(p)-\bar n_0F(n),\quad
 \Delta=\operatorname{Re}(\bar X_+X_--\bar Y_+Y_-),\quad
 \mathcal T=\frac{|P_\perp|^2+|N_\perp|^2}{2c}+
                    \operatorname{Im}P_\perp^*N_\perp .
$$
Solving (8) and its partner for the sum of defects in (4), and using (2), gives exactly
$$
\begin{aligned}
 \delta={}&\frac{\mathcal D_P+\mathcal D_N}{2c}
 +\frac c2|Y-iLX|^2+\mathcal T\\
 &+\frac1c\left[h\operatorname{Re}Z-\frac b2(p^*Jp-n^*Jn)\right]
 +\frac{\gamma\operatorname{Im}Z+|F(q)|^2-c^2q^*Jq/2}{cK}.
\end{aligned} \tag{10}
$$
The last numerator tends to $c^2$. Indeed substitute $p_{0,d}=R(\alpha,\beta)^t$, $n_{0,d}=iR(\beta,\alpha)^t$ in the limit: expansion gives $c^2(|\alpha|^2+|\beta|^2)$, also for complex amplitudes. As $\operatorname{Re}\bar p_0 F(p)=c^2|X|^2/2+c\operatorname{Re}\bar X_+ X_-$ and $p^*Jp=2c\operatorname{Re}\bar X_+X_--|P_\perp|^2$, the square bracket divided by $c$ is $(h-b)\Delta+o(\rho)$. Also $|\Delta|\le |Y-iLX|$, by subtracting the quadratic forms of $L/2$ and using $|X|,|Y|\le1$. If $\alpha\beta\ne0$, the stronger estimate after (6) makes this product $o(\rho)$, and $\mathcal T\ge0$.

**One vanishing amplitude.** Completing a square against $c|Y-iLX|^2/2$ costs at most $(h-b)^2/(2c)$. We must pay for this without spending any directional defect. Let $e'$ be the unit projection of $e$ onto $d^\perp$. By (2), (3), (6), the component of $P_\perp$ on $e'$ is
$$
 \frac{p_e-\ell p_d}{\sqrt{1-\ell^2}}
   =u_1\alpha+u_2\beta+o(\sqrt\rho),
 \qquad u_1=\sqrt A(h-\ell),\quad u_2=\sqrt B(h+\ell).
$$
Its partner is $i(u_1\beta+u_2\alpha)+o(\sqrt\rho)$. Other components contribute nonnegatively to $\mathcal T$. If $\alpha\beta=0$, this gives
$$
 2c\mathcal T\ge u_1^2+u_2^2+2cu_1u_2+o(\rho)
      =(h-b)^2+c^2 h^2+o(\rho),
$$
proving (9) also in this case. Since $\delta=O(\varepsilon)$, (9) gives $K^{-1}=O(\varepsilon)$.

\newpage
## 5. A two-dimensional filling bound

Fix a varying sector, say $P$. Write
$$
 x_j=\lim X_j,\qquad
 d_P=\tfrac12|U_+^P-U_-^P|,\qquad
 a_j^P=\frac{|x_j|^2}{c\sqrt{m_j}} .
$$
We claim
$$
 \mathcal D_P\ \ge\
 \left(2c^2d_P\sum_j m_j^2 a_j^P-o(1)\right)\frac K M . \tag{11}
$$
Use $Y,N$ instead for the other sector. If the sector is constant we only assert nonnegativity, consistent with $d_P=0$.

Consider a pole $j$ with $x_j\ne0$. Its hemisphere mass tends to $m_j$, and in probability there $v\to jd$, $S\to U_j^P$. Put $t=K(u-h)$. By the mode equation $t$ converges in probability to a finite real $\tau_j$, since $S$ has nonzero limit. The limiting numerator $q_0-jq_d$ equals $2\sqrt{m_{-j}}(x_{-j}-i x_j)$. Consequently
$$
 \tau_j x_j=c x_{-j},\qquad
 \frac{|U_j^P|}{|\tau_j-i c|}=a_j^P. \tag{12}
$$
For $N$ the corresponding equation has $-c$ on the right, with the same modulus formula. We never divide by a vanishing limiting amplitude.

Choose an orthonormal frame $e,d',w$ with $d'$ the unit projection of $d$ perpendicular to $e$. On a fixed small rectangle around $(\tau_j,0)$ use coordinates
$$
 v=u e+yw+j\sqrt{1-u^2-y^2}\,d',\qquad u=h+t/K .
$$
By (6), $d'\to d$. The two real coordinates to use for area are projections onto complex phases of
$$
 S-S_0-D\cdot V',\qquad D_{d'} V'_w-D_w V'_{d'} . \tag{13}
$$
Choose phases separately so their limiting derivatives in $t,y$ respectively are positive real after projection. In detail, $D_{d'}\to (U_+^P-U_-^P)/2$, $D_w\to0$ by (3), (6) and the definition of $D$. At the limiting center, the first derivative in $t$ is $-U_j^P/(\tau_j-ic)$ from $S=(q_0-v\cdot\mathbf q)/(t-i\gamma)$, and the first derivative in $y$ vanishes since $\mathbf q$ limits to the flux axis. For the determinant the $t$ derivative tends to zero and the $y$ derivative tends to the limit of $D_{d'}$.

\newpage

Thus on rectangles shrinking sufficiently slowly, still carrying mass $m_j+o(1)$, the real Jacobian matrix converges uniformly to $\operatorname{diag}(a_j^P,d_P)$. This follows directly by differentiation: $W\to1$, $\partial_t v=O(K^{-1})$, $\gamma\to c$, and $\partial_y v=w+o(1)$. The maps are injective there by integrating the derivative on segments and comparing with the invertible diagonal map. The two rectangles, if both used, refer to disjoint neighborhoods on the sphere.

The density in $(t,y)$ is bounded by $M/(4\pi K\sqrt{1-u^2-y^2})$. Hence in the two real coordinates of (13) the bound is
$$
 (1+o(1))\frac{M}{4\pi K a_j^P d_P}.
$$
Mass $m$ in the plane with density at most $B_0$ has second moment about zero at least $m^2/(2\pi B_0)$: replacing it by a disk centered at zero filled at the cap moves mass inward. Since $W=1+o(1)$ and projection cannot increase the residuals, (7) yields (11). In particular $K=O(\varepsilon^{-1})$ since at least one product $a_j^P d_P$ or $a_j^N d_N$ is positive.

## 6. Polarization minimum

Put $r=|\alpha|$, $s=|\beta|$. The reverse triangle inequality for $d_P,d_N$ gives from (9), (11)
$$
 \delta\ \ge\ \frac cK+\frac K M C(r,s)+o(\varepsilon),
$$
$$
 C(r,s)=\frac{|\sqrt B r-\sqrt A s|(A^{3/2}r^2+B^{3/2}s^2)
            +|\sqrt B s-\sqrt A r|(A^{3/2}s^2+B^{3/2}r^2)}c .
$$
By symmetry take $r\ge s$, $t=s/r\in[0,1]$. The derivative of $c C$ times $(1+t^2)^{5/2}$ equals
$$
 \begin{cases}
 -\tfrac58(t+1)(t^2+(-3+6\sqrt3/5)t+1),&0<t<1/\sqrt3,\\
 \tfrac12(1-t)(t^2+(3+3\sqrt3/4)t+1),&1/\sqrt3<t<1 .
 \end{cases}
$$
Hence it decreases then increases. The minimum occurs at $(r,s)=(\sqrt A,\sqrt B)$ up to exchange, with value for $C$
$$
 C_*=\frac f c(A^{3/2}B+B^{3/2}A).
$$
Therefore $\delta/\varepsilon\ge 2\sqrt{c C_*}+o(1)$. This is a subsequence argument for arbitrary near-ceiling modes: a sequence beating the bound would itself have $\delta=O(\varepsilon)$ and admit the extractions used above. It applies to the supremum by approximation, without assuming it is attained.

\newpage
## 7. Admissible measures for the matching bound

Fix $\kappa>0$, slack $\nu>0$ and width $T_0>0$. Let $K=\kappa/\varepsilon$, $k=K e_1$, $x_0=-c^2$. Use $t=K v_1-x_0$ in this construction. The centers in the two sectors are
$$
 t_j^P=1-jf,\qquad t_j^N=-(1+jf).
$$
For each pole and sector use $(\xi,\zeta)$ uniform in the unit disk and place a patch at
$$
 t=t_j^{P,N}+\sigma+\sqrt{\varepsilon}\,T_j\xi,\quad
 v_2=\sqrt{\varepsilon}\,H_j\zeta,\quad
 v_d=j\sqrt{1-v_1^2-v_2^2}. \tag{14}
$$
Let $T_j H_j=4\kappa m_j(1+\nu)$. In $P$ set $T_j=T_0$. In $N$ impose
$$
 a_j^N T_j=(f/c)H_j,\qquad a_j^N=\frac{m_{-j}}{c\sqrt{m_j}}.
$$
These parameters are fixed as $\varepsilon\to0$. A patch of mass $p_j$ has density relative to normalized solid angle
$$
 \frac{4\kappa M p_j |v_d|}{T_j H_j}\le M
$$
for small $\varepsilon$ provided $p_j=m_j+O(\varepsilon)$.

**Exact constraints for $P$.** Give the patches masses $p_+,1-p_+$; set the common shift $\sigma=f(2p_+-1)-f^2$. This makes the mean of $v_1$ zero. Solve for mean $v_d=f$: the mean is $2p_+-1+O(\varepsilon)$ uniformly near $A$, so continuity gives $p_+=A+O(\varepsilon)$ by bracketing. The shift is $O(\varepsilon)$.

**Exact constraints for $N$.** Use $\sigma=0$. Add a cap uniform in solid angle about
$$
                  v_*=(3/5,0,4/5)
$$
of normalized area $\varepsilon^2$, hence mean $(1-\varepsilon^2)v_*$. Choose the two patch masses and the cap mass $\lambda/K$ by the three linear constraints on total mass and means of $v_d,K v_1$. In the limit the first two equations fix masses $A,B$ and the last is $-2+(3/5)\lambda=0$. The coefficient matrix is invertible in the limit and changes by $O(\varepsilon)$, so the masses are $m_j+O(\varepsilon)$ and $(10/3+O(\varepsilon))/K$. All are positive. The cap density is $M\lambda/K\le M$ for small $\varepsilon$. Supports within each sector are disjoint for small $\varepsilon$ and reflection in $v_2$ gives its exact zero mean.

\newpage

## 8. A growing root and its loss

Use $\Omega=\omega-x_0$ here as a frequency variable. Near $\Omega=ic$, (1) converges to
$$
 1-c^2\prod_{j=\pm1}\left(\frac{1}{t_j^P-\Omega}
                       -\frac{1}{t_j^N-\Omega}\right)
 =\frac{(4\Omega^2-13)(4\Omega^2+3)}
         {(2\Omega-3)(2\Omega-1)(2\Omega+1)(2\Omega+3)}. \tag{15}
$$
Indeed the limiting spatial directions are $\pm d$ and the kernel between opposite poles is two, vanishing on the same pole. The cap is negligible. The matrix error is $O(\varepsilon)$ uniformly on a small closed disk: the linear terms in $\xi,\zeta$ integrate to zero, the denominators are bounded away from zero and all remaining changes on the patches are $O(\varepsilon)$ after averaging. Each cap entry is $O(\varepsilon^2)$ since $v_1$ stays positive there. Thus the simple zero persists at $\Omega=ic+O(\varepsilon)$ by Rouché's theorem and the simple-root lower bound.

At the limiting root the amplitudes are
$$
 U_j^P=1,\qquad U_j^N=i(1-jf)/c.
$$
They have sector norms one and give fields $1-fv_d$ and $ic$, verifying the limiting mode equations. Choose a null vector within $O(\varepsilon)$ of this limiting difference moment: a nonzero order-three minor persists since the determinant has a simple zero, so fix one component and solve. The quotient for $S$ then gives moments $p,n$ within $O(\varepsilon)$ of their limits by the same averaging. Normalizing costs only a factor $1+O(\varepsilon)$ by averaging $|S|^2$. In (4), $Y-iLX$, $P_\perp$ and $N_\perp$ are therefore $O(\varepsilon)$.

The pointwise sum in (3) is
$$
 \left|S-\sum_j l_jX_j/\sqrt{m_j}\right|^2+
 l_+l_-\left|X_+/\sqrt A-X_-/\sqrt B\right|^2 ,
$$
and likewise for $Y$. On a patch the first residual before squaring is
$$
 -\frac{U_j^{P,N}}{t_j^{P,N}-ic}\sqrt\varepsilon\,T_j\xi+O(\varepsilon)
$$
since the limiting numerator has only time and axial components. The absolute derivative factor is $a_j^P=\sqrt{m_j}/c$ or $a_j^N$ from §7. Also $4l_+l_-=v_1^2+v_2^2=\varepsilon H_j^2\zeta^2+O(\varepsilon^2)$, and $d_P=0,d_N=f/c$. The disk second moments are both $1/4$. On the cap $S=O(\varepsilon)$ and the integrand of $E_N$ tends uniformly to
$$
                   \tfrac9{10}\cdot\tfrac13+\tfrac1{10}\cdot3=\tfrac35 .
$$
Thus the cap alone contributes $c/K+o(\varepsilon)$ to (4).

\newpage
## 9. Combining the costs

Substituting the patch moments and cap into (4) gives
$$
 \frac{\delta}{\varepsilon}
 =\frac c\kappa+\frac{T_0^2}{8c}\sum_j m_j^2
  +\frac c8\sum_j m_j\big[(a_j^N T_j)^2+(f H_j/c)^2\big]+o(1)
 =\frac c\kappa+\frac{T_0^2(A^2+B^2)}{8c}+
       (1+\nu)\kappa C_*+o(1).
$$
First take $M\to\infty$ at fixed parameters, then take $T_0,\nu\downarrow0$. Uniformity as the aspect ratios diverge is neither asserted nor required. Taking $\kappa=\sqrt{c/C_*}$ yields the upper bound $2\sqrt{c C_*}$ on the limsup of the scaled optimal loss. With §6 this proves the theorem, since $4c C_*=3(1+\sqrt3)/16$.

**Interpretation.** The nonconstant sector pays both a narrow streaming cost and an angular cost; the ellipse balances them. The constant sector can use arbitrarily thin streaming widths at a fixed area by increasing the other width. The cap balancing the flux sits away from the poles. Its nonzero axial component matters: placing all this compensating mass at the end of the streaming axis would change the coefficient.

## Checks and sources

An independent check of §8 differentiates the determinant of the time and flux-axis block. The other two diagonal entries tend to one; their off-block couplings are $O(\varepsilon)$ by reflection or the small $v_1$. For a patch let $D_0=t_j^{P,N}-ic$ and let $\sigma_1$ denote the coefficient of $\varepsilon$ in $\sigma$. The first correction to the inverse denominator at fixed $\Omega=ic$ is $-\sigma_1/D_0^2+T_j^2/(4D_0^3)$. The mean axial coordinate changes by $-j H_j^2\varepsilon/8$ to first order. Using the resulting masses and differentiating the simple zero in (15) gives the same loss, including the cap term. See **algebra.py** for symbolic checks.

**direct.py** instead integrates the full four-dimensional response numerically. **spatial.py** tests (10) on finite modes with different spatial supports sharing one pole. The discrete test only checks algebra away from $W=0$. These are diagnostics, not requirements on the measures in the theorem.

[1] X. Zhang and Z. Cui, [Physics Commons PC-90361, proposal #3355](https://github.com/OpenRSI-Foundation/physics-commons/issues/3355), December 2026. [Angular density limits on fast flavor growth](https://github.com/DelicateNorman/angular-cap-fast-flavor/blob/357bcdf918677a6ff7d76c890757fe09d5872d6b/proof.md), §§1–8. This supplies the earlier order estimates and directional method. We included the needed derivations to specify the defects and limiting cases.

[2] M. Sujan Islam et al., [Closure-Free Bounds on Fast Neutrino Flavor Growth over Three-Dimensional Wavevectors: Applications to Neutron-Star Mergers](https://arxiv.org/pdf/2612.22528v1), December 2026. Equations (2.3)–(2.6), Theorem 1 and §3.2. The sharp grouped ceiling there does not impose a common finite angular density cap.

[3] J. Tsuzurugi, [Which Fast Neutrino Flavor Instabilities Are Compatible with Angular Transport Moments?](https://doi.org/10.5281/zenodo.24767429), version 16, December 2026. Sections III–IV on the two disks and the distinct counterstreaming benchmark.

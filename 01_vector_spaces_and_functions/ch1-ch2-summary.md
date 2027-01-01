# Chapters 1 & 2 Summary: Vector Spaces and Extended Real-Valued Functions

The first two chapters of Amir Beck's *First-Order Methods in Optimization* establish the geometric and analytical machinery required for nonsmooth convex analysis, subgradient calculus, and algorithmic convergence proofs. Chapter 1 defines the ambient spaces, distance metrics, and duality pairings in which decision variables and gradients live, while Chapter 2 lifts these geometric ideas to extended real-valued functions by translating function properties—such as closedness and convexity—into properties of sets via the epigraph.

---

## 1. Chapter 1: Vector Spaces and Geometric Foundations

### 1.1 Finite-Dimensional Spaces, Norms, and Inner Products (Sections 1.2–1.4, 1.6)

Throughout the monograph, the ambient spaces denoted by $\mathbb{E}$ and $\mathbb{V}$ are **finite-dimensional real inner product spaces** equipped with both an inner product $\langle \cdot, \cdot \rangle$ and a norm $\|\cdot\|$. A set of vectors $\{\mathbf{v}_1, \dots, \mathbf{v}_n\} \subseteq \mathbb{E}$ is linearly independent if $\sum_{i=1}^n \alpha_i \mathbf{v}_i = \mathbf{0}$ implies $\alpha_1 = \dots = \alpha_n = 0$, and forms a basis if it also spans $\mathbb{E}$; the common cardinality of all bases is the dimension $\dim(\mathbb{E})$.

A norm $\|\cdot\| : \mathbb{E} \to \mathbb{R}$ measures vector magnitude and induces the open ball $B(\mathbf{c}, r) = \{\mathbf{x} \in \mathbb{E} : \|\mathbf{x} - \mathbf{c}\| < r\}$ and closed ball $B[\mathbf{c}, r] = \{\mathbf{x} \in \mathbb{E} : \|\mathbf{x} - \mathbf{c}\| \le r\}$ for center $\mathbf{c} \in \mathbb{E}$ and radius $r > 0$. An inner product $\langle \cdot, \cdot \rangle$ pairs two vectors into a real scalar, satisfying commutativity, linearity, and positive definiteness. Crucially, the norm $\|\cdot\|$ and inner product $\langle \cdot, \cdot \rangle$ need not be coupled in general; when the norm is induced directly by the inner product via

$$\|\mathbf{x}\| = \sqrt{\langle \mathbf{x}, \mathbf{x} \rangle},$$

the space is called a **Euclidean space** and $\|\cdot\|$ is the **Euclidean norm**.

### 1.2 Affine Sets vs. Convex Sets (Section 1.5)

Optimization constraints are modeled geometrically as subsets of $\mathbb{E}$, where two closure properties under linear combinations govern feasibility and separation.

* **Affine sets:** A set $S \subseteq \mathbb{E}$ is affine if for any $\mathbf{x}, \mathbf{y} \in S$ and any scalar $\lambda \in \mathbb{R}$, the entire infinite line $\lambda \mathbf{x} + (1 - \lambda)\mathbf{y}$ remains in $S$. The smallest affine set containing $S$ is its affine hull $\operatorname{aff}(S)$. A canonical example is the **hyperplane**, defined for $\mathbf{a} \in \mathbb{E}$ and $b \in \mathbb{R}$ as $H_{\mathbf{a}, b} = \{\mathbf{x} \in \mathbb{E} : \langle \mathbf{a}, \mathbf{x} \rangle = b\}$.
* **Convex sets:** A set $C \subseteq \mathbb{E}$ is convex if for any $\mathbf{x}, \mathbf{y} \in C$ and $\lambda \in [0, 1]$, the closed line segment $[\mathbf{x}, \mathbf{y}] = \{\alpha \mathbf{x} + (1 - \alpha)\mathbf{y} : \alpha \in [0, 1]\}$ lies in $C$. Similarly, the open line segment $(\mathbf{x}, \mathbf{y})$ restricts $\alpha \in (0, 1)$ when $\mathbf{x} \neq \mathbf{y}$ and is $\emptyset$ when $\mathbf{x} = \mathbf{y}$. Every affine set is convex, and open and closed balls are always convex regardless of the choice of norm. Another fundamental convex set is the **half-space** $H_{\mathbf{a}, b}^- = \{\mathbf{x} \in \mathbb{E} : \langle \mathbf{a}, \mathbf{x} \rangle \le b\}$.

### 1.3 Concrete Spaces: $\mathbb{R}^n$, $\mathbb{R}^{m \times n}$, and Cartesian Products (Sections 1.7–1.9)

Beck standardizes notation across vector, matrix, and product spaces to unify algorithmic analysis across problem domains. The table below summarizes the primary spaces, subsets, and default inner products used throughout the book.

| Space | Default Inner Product | Key Subsets & Operators |
| :--- | :--- | :--- |
| $\mathbb{R}^n$ (column vectors) | Dot product $\langle \mathbf{x}, \mathbf{y} \rangle = \sum_{i=1}^n x_i y_i$ | $\Delta_n = \{\mathbf{x} \ge \mathbf{0} : \mathbf{e}^T \mathbf{x} = 1\}$ (unit simplex), $\operatorname{Box}[\mathbf{l}, \mathbf{u}]$, $\mathbb{R}_+^n$, $\mathbb{R}_{++}^n$, $[\mathbf{x}]_+$, $\|\mathbf{x}\|_p$, $\mathbf{a} \odot \mathbf{b}$ |
| $\mathbb{R}^{m \times n}$ (matrices) | Dot product $\langle \mathbf{A}, \mathbf{B} \rangle = \operatorname{Tr}(\mathbf{A}^T \mathbf{B})$ | $\mathbb{S}^n$ (symmetric), $\mathbb{S}_+^n$ (PSD, $\mathbf{A} \succeq \mathbf{0}$), $\mathbb{S}_{++}^n$ (PD, $\mathbf{A} \succ \mathbf{0}$), $\mathbb{O}^n$ (orthogonal), $\|\mathbf{A}\|_F = \sqrt{\operatorname{Tr}(\mathbf{A}^T \mathbf{A})}$ |
| $\mathbb{E}_1 \times \dots \times \mathbb{E}_m$ (product) | $\sum_{i=1}^m \langle \mathbf{v}_i, \mathbf{w}_i \rangle_{\mathbb{E}_i}$ | Composite $\ell_p$-norm $\left(\sum_{i=1}^m \|\mathbf{u}_i\|_{\mathbb{E}_i}^p\right)^{1/p}$ and weighted $\ell_2$-norm $\sqrt{\sum_{i=1}^m \omega_i \|\mathbf{u}_i\|_{\mathbb{E}_i}^2}$ |

By convention, if $\mathbb{E}_1, \dots, \mathbb{E}_m$ are Euclidean spaces, then their Cartesian product $\mathbb{E}_1 \times \dots \times \mathbb{E}_m$ is also treated as a Euclidean space with norm $\sqrt{\sum_{i=1}^m \|\mathbf{u}_i\|_{\mathbb{E}_i}^2}$.

### 1.4 Dual Spaces, Dual Norms, and Adjoint Transformations (Sections 1.10–1.13)

While decision variables and step directions reside in $\mathbb{E}$, gradients and subgradients reside in the **dual space** $\mathbb{E}^*$. Formally, $\mathbb{E}^*$ is the space of linear functionals on $\mathbb{E}$, but Beck identifies each functional with a vector in $\mathbb{E}$ via the inner product. Consequently, **$\mathbb{E}^*$ and $\mathbb{E}$ share the exact same elements and inner product, differing only in their endowed norm**.

The **dual norm** on $\mathbb{E}^*$ is defined for $\mathbf{y} \in \mathbb{E}^*$ as the maximum inner product with a unit-norm vector in $\mathbb{E}$:

$$\|\mathbf{y}\|_* \equiv \max_{\mathbf{x}} \{\langle \mathbf{y}, \mathbf{x} \rangle : \|\mathbf{x}\| \le 1\} = \max_{\mathbf{x}} \{\langle \mathbf{y}, \mathbf{x} \rangle : \|\mathbf{x}\| = 1\}.$$

This definition immediately yields **Lemma 1.4 (Generalized Cauchy–Schwarz Inequality)**:

$$|\langle \mathbf{y}, \mathbf{x} \rangle| \le \|\mathbf{y}\|_* \|\mathbf{x}\| \quad \forall \mathbf{y} \in \mathbb{E}^*,\; \mathbf{x} \in \mathbb{E}.$$

Euclidean norms are self-dual ($\|\cdot\| = \|\cdot\|_*$, so $\mathbb{E} = \mathbb{E}^*$). For $\ell_p$-norms on $\mathbb{R}^n$ with $p > 1$, the dual norm is the $\ell_q$-norm where $1/p + 1/q = 1$, while $\ell_1$ and $\ell_\infty$ are duals of each other. For a $\mathbf{Q}$-norm with $\mathbf{Q} \in \mathbb{S}_{++}^n$, the dual norm is $\|\cdot\|_{\mathbf{Q}^{-1}}$; in particular, if $\|\mathbf{x}\| = \sqrt{\sum_{i=1}^n w_i x_i^2}$ with $w_i > 0$, then $\|\mathbf{x}\|_* = \sqrt{\sum_{i=1}^n \frac{1}{w_i} x_i^2}$. In finite-dimensional spaces, the bidual space $\mathbb{E}^{**}$ coincides with $\mathbb{E}$ and $\|\cdot\|_{**} = \|\cdot\|$.

For a linear transformation $\mathcal{A} : \mathbb{V} \to \mathbb{E}$, its **adjoint transformation** $\mathcal{A}^T : \mathbb{E}^* \to \mathbb{V}^*$ is defined by the identity

$$\langle \mathbf{y}, \mathcal{A}(\mathbf{x}) \rangle = \langle \mathcal{A}^T(\mathbf{y}), \mathbf{x} \rangle \quad \forall \mathbf{x} \in \mathbb{V},\; \mathbf{y} \in \mathbb{E}^*.$$

When $\mathcal{A}(\mathbf{x}) = \mathbf{A}\mathbf{x}$ under the standard dot product, $\mathcal{A}^T(\mathbf{x}) = \mathbf{A}^T \mathbf{x}$. For a matrix-to-vector map $\mathcal{A} : \mathbb{R}^{m \times n} \to \mathbb{R}^k$ with components $\operatorname{Tr}(\mathbf{A}_i^T \mathbf{X})$, the adjoint is $\mathcal{A}^T(\mathbf{y}) = \sum_{i=1}^k y_i \mathbf{A}_i$. The adjoint is involutive, satisfying $(\mathcal{A}^T)^T = \mathcal{A}$.

---

## 2. Chapter 2: Extended Real-Valued Functions

### 2.1 Effective Domain, Epigraphs, and Properness (Section 2.1)

To encode constraints directly into objective functions, Beck considers extended real-valued functions $f : \mathbb{E} \to [-\infty, \infty]$ (or $(-\infty, \infty]$ when $-\infty$ is excluded), adopting the arithmetic convention $0 \cdot \infty = \infty \cdot 0 = 0 \cdot (-\infty) = (-\infty) \cdot 0 = 0$ and writing $\min/\max$ in place of $\inf/\sup$ without implying attainment.

Three foundational objects bridge functions and sets:

* **Effective domain:** $\operatorname{dom}(f) = \{\mathbf{x} \in \mathbb{E} : f(\mathbf{x}) < \infty\}$.
* **Epigraph:** $\operatorname{epi}(f) = \{(\mathbf{x}, y) \in \mathbb{E} \times \mathbb{R} : f(\mathbf{x}) \le y\}$, representing the set of points on or above the graph of $f$ in $\mathbb{E} \times \mathbb{R}$. Because $y \in \mathbb{R}$ is finite, $(\mathbf{x}, y) \in \operatorname{epi}(f)$ implies $\mathbf{x} \in \operatorname{dom}(f)$.
* **Proper function:** A function $f$ is proper if it never attains $-\infty$ and $\operatorname{dom}(f) \neq \emptyset$.

The **indicator function** $\delta_C$ of a set $C \subseteq \mathbb{E}$ equals $0$ for $\mathbf{x} \in C$ and $\infty$ for $\mathbf{x} \notin C$, so $\operatorname{dom}(\delta_C) = C$ and $\operatorname{epi}(\delta_C) = C \times \mathbb{R}_+$. A function $f$ is **closed** (Definition 2.2) if $\operatorname{epi}(f)$ is a closed subset of $\mathbb{E} \times \mathbb{R}$; by Proposition 2.3, $\delta_C$ is closed if and only if $C$ is closed. Notably, a function can be closed even when $\operatorname{dom}(f)$ is not closed—for example, $f(x) = 1/x$ for $x > 0$ and $\infty$ for $x \le 0$ has an open domain $(0, \infty)$, yet $\operatorname{epi}(f) = \{(x, y) : xy \ge 1, x > 0\}$ is closed.

### 2.2 Closedness, Lower Semicontinuity, and Existence of Minimizers (Section 2.2)

Checking whether $\operatorname{epi}(f)$ is closed directly can be cumbersome; **Theorem 2.6** provides two equivalent characterizations for $f : \mathbb{E} \to [-\infty, \infty]$:

1. $f$ is lower semicontinuous.
2. $f$ is closed ($\operatorname{epi}(f)$ is closed).
3. For every $\alpha \in \mathbb{R}$, the level set $\operatorname{Lev}(f, \alpha) = \{\mathbf{x} \in \mathbb{E} : f(\mathbf{x}) \le \alpha\}$ is closed.

By **Theorem 2.7**, closedness is preserved under affine precomposition $f(\mathcal{A}(\mathbf{x}) + \mathbf{b})$, nonnegative linear combinations $\sum_{i=1}^m \alpha_i f_i$ (for $f_i : \mathbb{E} \to (-\infty, \infty]$), and arbitrary pointwise maxima $\max_{i \in I} f_i(\mathbf{x})$. Closedness is essential for guaranteeing that optimization problems have solutions: **Theorem 2.12 (Weierstrass Theorem for Closed Functions)** establishes that if $f : \mathbb{E} \to (-\infty, \infty]$ is proper and closed and $C$ is a compact set with $C \cap \operatorname{dom}(f) \neq \emptyset$, then $f$ is bounded below on $C$ and attains its minimum on $C$.

### 2.3 Convexity, Preserving Operations, and Continuity (Section 2.3)

A function $f : \mathbb{E} \to [-\infty, \infty]$ is **convex** (Definition 2.15) if $\operatorname{epi}(f)$ is a convex subset of $\mathbb{E} \times \mathbb{R}$. For proper functions $f : \mathbb{E} \to (-\infty, \infty]$, this is equivalent to $\operatorname{dom}(f)$ being convex and Jensen's inequality holding for all $\mathbf{x}, \mathbf{y} \in \mathbb{E}$ and $\lambda \in [0, 1]$:

$$f(\lambda \mathbf{x} + (1 - \lambda)\mathbf{y}) \le \lambda f(\mathbf{x}) + (1 - \lambda) f(\mathbf{y}).$$

Mirroring Theorem 2.7, **Theorem 2.16** shows that convexity is preserved under affine precomposition, nonnegative linear combinations, and arbitrary pointwise maxima. Additionally, convexity is preserved under partial minimization (**Theorem 2.18**) and **infimal convolution** (**Theorem 2.19**). For instance, for any nonempty convex set $C \subseteq \mathbb{E}$, the distance function $d_C(\mathbf{x}) = \min_{\mathbf{y} \in C} \|\mathbf{x} - \mathbf{y}\|$ can be written as the infimal convolution $(\delta_C \square \|\cdot\|)(\mathbf{x})$, immediately proving that $d_C$ is convex.

Regarding regularity, **Theorem 2.21** guarantees that any convex function $f : \mathbb{E} \to (-\infty, \infty]$ is **locally Lipschitz continuous** on $\operatorname{int}(\operatorname{dom}(f))$. While boundary points of $\operatorname{dom}(f)$ can fail to be continuous in higher dimensions, **Theorem 2.22** proves that any proper closed convex univariate function $f : \mathbb{R} \to (-\infty, \infty]$ is continuous over its entire domain $\operatorname{dom}(f)$.

### 2.4 Support Functions and Strict Separation (Sections 2.4–2.5)

For a nonempty set $C \subseteq \mathbb{E}$, its **support function** $\sigma_C : \mathbb{E}^* \to (-\infty, \infty]$ is defined as

$$\sigma_C(\mathbf{y}) = \max_{\mathbf{x} \in C} \langle \mathbf{y}, \mathbf{x} \rangle.$$

Because $\sigma_C$ is a pointwise maximum of linear (hence closed and convex) functions $\mathbf{y} \mapsto \langle \mathbf{y}, \mathbf{x} \rangle$, **Lemma 2.23** guarantees that $\sigma_C$ is always closed and convex, even if $C$ itself is neither closed nor convex. Key properties (**Lemma 2.24**) include subadditivity ($\sigma_C(\mathbf{y}_1 + \mathbf{y}_2) \le \sigma_C(\mathbf{y}_1) + \sigma_C(\mathbf{y}_2)$), positive homogeneity with respect to set scaling ($\sigma_{\alpha C} = \alpha \sigma_C$ for $\alpha \ge 0$), and additivity over Minkowski sums ($\sigma_{A+B} = \sigma_A + \sigma_B$). For a finite set $C = \{\mathbf{b}_1, \dots, \mathbf{b}_m\}$, $\sigma_C(\mathbf{y}) = \max\{\langle \mathbf{b}_1, \mathbf{y} \rangle, \dots, \langle \mathbf{b}_m, \mathbf{y} \rangle\}$ (Example 2.25); for any cone $K \subseteq \mathbb{E}$, its support function equals the indicator of its polar cone $K^\circ = \{\mathbf{y} \in \mathbb{E}^* : \langle \mathbf{y}, \mathbf{x} \rangle \le 0 \;\forall \mathbf{x} \in K\}$, namely $\sigma_K = \delta_{K^\circ}$ (Example 2.26).

The geometric engine connecting support functions back to sets is **Theorem 2.33 (Strict Separation Theorem)**: if $C \subseteq \mathbb{E}$ is nonempty, closed, and convex and $\mathbf{y} \notin C$, then there exist $\mathbf{p} \in \mathbb{E}^* \setminus \{\mathbf{0}\}$ and $\alpha \in \mathbb{R}$ such that

$$\langle \mathbf{p}, \mathbf{y} \rangle > \alpha \ge \langle \mathbf{p}, \mathbf{x} \rangle \quad \forall \mathbf{x} \in C.$$

Strict separation implies **Lemma 2.34**: two nonempty closed convex sets $A, B \subseteq \mathbb{E}$ satisfy $\sigma_A = \sigma_B$ if and only if $A = B$. Moreover, by **Lemma 2.35**, $\sigma_A = \sigma_{\operatorname{cl}(A)} = \sigma_{\operatorname{conv}(A)}$ for any nonempty set $A \subseteq \mathbb{E}$—which directly yields $\sigma_{\Delta_n}(\mathbf{y}) = \max_{i=1,\dots,n} y_i$ since the unit simplex is the convex hull of the standard basis vectors (Example 2.36).

---

## 3. Quick-Reference Summary of Core Results

The table below consolidates the primary lemmas and theorems from Chapters 1 and 2 that serve as direct prerequisites for subdifferential calculus (Chapter 3) and conjugate duality (Chapter 4).

| Result | Name / Topic | Core Takeaway |
| :--- | :--- | :--- |
| **Lemma 1.4** | Generalized Cauchy–Schwarz | $|\langle \mathbf{y}, \mathbf{x} \rangle| \le \|\mathbf{y}\|_* \|\mathbf{x}\|$ for all $\mathbf{y} \in \mathbb{E}^*, \mathbf{x} \in \mathbb{E}$. |
| **Theorem 2.6** | Closedness Equivalence | Lower semicontinuity $\iff$ closed $\operatorname{epi}(f)$ $\iff$ closed $\operatorname{Lev}(f, \alpha)$ for all $\alpha \in \mathbb{R}$. |
| **Theorem 2.12** | Weierstrass Theorem | Proper closed $f$ attains its minimum on any compact $C$ meeting $\operatorname{dom}(f)$. |
| **Theorems 2.7 & 2.16** | Preserving Operations | Closedness and convexity are preserved under affine precomposition, $\sum \alpha_i f_i$ ($\alpha_i \ge 0$), and $\max_{i \in I} f_i$. |
| **Theorem 2.21** | Local Lipschitz Continuity | Convex $f : \mathbb{E} \to (-\infty, \infty]$ is locally Lipschitz on $\operatorname{int}(\operatorname{dom}(f))$. |
| **Lemma 2.23** | Support Functions | $\sigma_C$ is always closed and convex for any nonempty $C \subseteq \mathbb{E}$. |
| **Theorem 2.33 & Lemma 2.34** | Strict Separation | A point outside a nonempty closed convex set can be strictly separated; hence $\sigma_A = \sigma_B \iff A = B$ on closed convex sets. |

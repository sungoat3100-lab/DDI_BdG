! ============================================================================
!  spinor_bdg_modules_uv.f90
!
!  スピン1 双極子スピノールBECの Bogoliubov-de Gennes (BdG) 励起スペクトル
!  ---- ルートA (omega を直接求め、u と v をそのまま得る) 対応版モジュール ----
!
!  これまでの spinor_bdg.f90 (omega^2 定式化用モジュール) の完全な上位互換。
!  既存のルーチン (apply_A, apply_B, apply_Lminus, apply_Lplus,
!  apply_M2_operator, classify_mode, ...) はそのまま残してあるので、
!  spinor_bdg_main_omega2.f90 (ルートB) はこのファイルに対しても
!  そのままビルドできる。
!
!  ---------------------------------------------------------------------
!  【なぜルートAを書き直すのか】
!
!  ルートB (omega^2 = L_- L_+ の実固有値問題) は次元が半分・実数演算で
!  高速だが、返ってくるのは f = u+v の実ベクトル1本だけである。ここから
!  u, v を分離するには g = L_+ f / omega を経由する必要があり、
!
!    (i)  omega -> 0 の南部-Goldstoneモード近傍で g が発散して分離不能
!    (ii) apply_Lplus が real(8) を返すため、gd>0 で A,B に虚部が残る場合
!         (DDIの非対角項がスピン成分を混合する場合) に虚部を取りこぼす
!         -> 実際 [uv check] の残差が 1.8e-2 まで悪化していた
!    (iii) f が実数なので方位角フーリエ係数が c_{-m} = conj(c_m) を満たし、
!         power(+m) = power(-m) が厳密に成立する。つまり1本の実ベクトルには
!         符号付き m を割り当てられず、m=+1 と m=-1 を原理的に分離できない
!
!  という制約があった。(iii) のせいで、縮退部分空間の中で J_z を対角化する
!  という手の込んだ後処理 (ANALYZE_JZ ブロック) や、逆巻き構造を見るための
!  方位角射影 (OUTPUT_REVWIND ブロック) が必要になっていた。
!
!  ルートA (フルBdG, 6*n3 次元, 複素非対称, znaupd/zneupd) では u, v が
!  複素のまま直接得られるので、
!
!    - omega^2 の平方根を取る操作が不要 (純虚数 omega もそのまま出る)
!    - BdGノルム Int(|u|^2 - |v|^2) がそのまま計算できる
!    - 1本のモードから符号付きの角運動量量子数 m_J が直接読める
!      -> 縮退部分空間の対角化が不要になる
!    - u_{+1} ~ e^{-i phi}, u_{-1} ~ e^{+i phi} という逆巻き構造が
!      固有ベクトルそのものに現れる -> 射影による再構成が不要になる
!
!  ---------------------------------------------------------------------
!  【ルートAの数値的な急所: ゼロモードのデフレーション】
!
!  BdG演算子 M は破れた連続対称性ごとに厳密なゼロモードを持ち、しかも
!  その点で M はジョルダンブロックを持つ (対角化不可能)。シフトインバート
!  なしの Arnoldi法 (znaupd) はこの非対角化可能な縮退に非常に弱く、
!  収束が極端に遅くなったり内部でクラッシュしたりする。
!
!  ★ 旧版からの重要な変更点:
!    旧 build_goldstone_vector は U(1)ゲージのゼロモード (psi0, -psi0) の
!    1本しかデフレーションしていなかった。しかし本コードのモデル系
!    (磁化ゼロの polar 状態 psi0 = (0, f, 0)) では、スピン回転 SO(3) のうち
!    x軸まわり・y軸まわりの回転も破れている。しかも polar 多様体の上では
!    スピン密度が恒等的にゼロ (f_i = psi0^dag F_i psi0 = 0) なので、
!    DDIを入れてもこの縮退は解けない。したがって gd の値によらず
!
!        ゲージ U(1)            : (u,v) = ( psi0,     -conjg(psi0)     )
!        スピン回転 F_x         : (u,v) = ( F_x psi0, -conjg(F_x psi0) )
!        スピン回転 F_y         : (u,v) = ( F_y psi0, -conjg(F_y psi0) )
!
!    の3本 (= M の固有値0の代数的重複度6) が常に存在する。1本しか
!    落としていなかったことが、旧ルートAが「1点あたり数万回の行列ベクトル積を
!    要してもなお収束しない」原因の中核だったと考えられる。
!
!    本版では候補ベクトルを4本 (ゲージ, F_x, F_y, F_z) 用意し、
!    ||M z|| / (||z|| * ||M||) を実際に測って、数値的にゼロモードである
!    ものだけを採用してGram-Schmidt直交化してから射影する
!    (build_null_space)。F_z psi0 = 0 (polar状態はm_F=0のみ) なので
!    通常F_zは自動的に棄却されるが、渦入りや磁化した基底状態に移行しても
!    そのまま動くように一般化してある。
!
!    なお、射影 P を掛けた M' = (I-P) M (I-P) では、ジョルダン鎖の相方 w
!    (M w = z を満たす一般化固有ベクトル) は M' w = 0 を満たす「普通の」
!    固有ベクトルに変わる。つまりデフレーションはジョルダンブロックを
!    解消する働きも持つ。結果として ARPACK は omega ~ 0 のモードを
!    (破れた対称性の数だけ) 返してくるが、これらは BdGノルムがゼロに
!    なるので後処理で識別できる。
!
!  ---------------------------------------------------------------------
!  【角運動量量子数の読み方 (符号の規約に注意)】
!
!  ansatz:  psi_m(r,t) = e^{-i mu t}[ psi0_m + u_m e^{-i omega t}
!                                            - v_m^* e^{+i omega^* t} ]
!
!  摂動が J_z = L_z + F_z の固有値 q を持つとき、成分ごとの方位角依存性は
!
!       u_m   ~ e^{ i (q - m_F) phi }        (m_F = +1, 0, -1)
!       v_m^* ~ e^{ i (q - m_F) phi }   =>   v_m ~ e^{ -i (q - m_F) phi }
!
!  したがって
!       q = < L_z + F_z >_u        (u には J_z をそのまま作用させる)
!       q = -< L_z - F_z >_v       (v には符号が反転した組み合わせを使う)
!
!  この非対称性は上記 ansatz の v_m^* から来るもので、うっかり v にも
!  L_z + F_z を作用させると符号がおかしくなる。mode_qz は is_u フラグで
!  この2つを切り替える。
!
!  また u の各スピン成分の巻き数は
!       m_L(+1) = q - 1,   m_L(0) = q,   m_L(-1) = q + 1
!  となる。特に q = 0 のモードでは m_F=+1 成分が e^{-i phi} (時計回り)、
!  m_F=-1 成分が e^{+i phi} (反時計回り) という逆巻き構造になる。
!  これは winding_spectrum で直接読み取れる。
!
!  ---------------------------------------------------------------------
!  【参考文献】
!    [1] S.-X. Deng, T. Shi, S. Yi, PRA 102, 013305 (2020).
!    [2] J. A. M. Huhtamaki, P. Kuopanportti, PRA 84, 043638 (2011).
!    [3] Y. Kawaguchi, M. Ueda, Phys. Rep. 520, 253 (2012).  (BdG形式の一般論)
!    [4] S. Ronen, D. C. E. Bortolotti, J. L. Bohn, PRA 74, 013623 (2006).
!    [5] K. Gawryluk et al., PRL 99, 130401 (2007).
!    [6] Y. Kawaguchi, H. Saito, M. Ueda, PRL 96, 080405 (2006).
!    [7] S. Yi, H. Pu, PRL 97, 020401 (2006).
! ============================================================================

module sbdg_data
    use fourier, only: fourier_ini3, forwardfft3d, backwardfft3d
    implicit none

    integer, parameter :: nx = 32, ny = 32, nz = 32
    integer, parameter :: n3 = nx*ny*nz
    integer, parameter :: ncomp = 3          ! mF = +1, 0, -1  (index 1,2,3)

    real(8), parameter :: L     = 16.0d0
    real(8), parameter :: R_cut = L/2.0d0
    real(8), parameter :: omr   = 1.0d0
    real(8), parameter :: omz   = 1.0d0

    ! --- 相互作用定数 (omega^2版と同じモデル系) ---
    real(8), parameter :: c0_val = 1000.0d0
    real(8), parameter :: c2_val =    50.0d0
    real(8) :: gd_val = 0.0d0                 ! 走査パラメータ

    real(8) :: Bfield = 0.0d0                 ! 線形ゼーマン項 (このモデル系では0)

    ! --- グリッド ---
    real(8) :: xg(nx), yg(ny), zg(nz)
    real(8) :: kx(nx), ky(ny), kz(nz)
    real(8) :: pot(nx,ny,nz)
    real(8) :: dip_kernel(n3)

    ! --- スピン1 行列 (F_x, F_y, F_z), index (alpha,beta,i) i=1:x,2:y,3:z ---
    complex(8) :: Fmat(3,3,3)

    ! --- 基底状態とそこから作る補助場 ---
    complex(8) :: psi0(nx,ny,nz,ncomp)
    real(8)    :: mu_chem
    complex(8) :: Fpsi0(nx,ny,nz,ncomp,3)     ! (F_i psi0)_m
    real(8)    :: n0_dens(nx,ny,nz)
    complex(8) :: Beff_gs_x(nx,ny,nz), Beff_gs_y(nx,ny,nz), Beff_gs_z(nx,ny,nz)

    ! ------------------------------------------------------------------
    !  ルートA用: ゼロモード部分空間 (デフレーション用)
    !
    !  候補: 1=ゲージU(1), 2=スピン回転F_x, 3=F_y, 4=F_z
    !  実際にゼロモードだったものだけを nullvec(:,1..n_null) に
    !  正規直交基底として格納する (build_null_space)。
    ! ------------------------------------------------------------------
    integer, parameter :: ND_BDG   = 6*n3
    integer, parameter :: NULL_MAX = 4
    ! ゼロモード判定の閾値。
    !  ★重要: この残差は「psi0 が GP 方程式をどれだけ正確に満たしているか」で
    !  頭打ちになる。虚時間発展は split-operator なので dt^2 の Trotter 誤差が
    !  残り、DT_IMAG=1e-3 でも残差は 1e-6 程度にしかならない。固定閾値を
    !  厳しくしすぎると「ゼロモードが1本も検出されない」という最悪の失敗を
    !  静かに起こすので、ゲージモード (U(1)は必ず破れているので解析的に
    !  厳密なゼロモード) の実測残差を数値的な床として使い、閾値を適応的に
    !  決める (build_null_space 参照)。
    real(8), parameter :: NULL_TOL       = 1.0d-6   ! 絶対的な下限
    real(8), parameter :: NULL_TOL_RATIO = 1.0d2    ! ゲージ残差の何倍まで許すか

    complex(8), allocatable :: nullvec(:,:)   ! (ND_BDG, NULL_MAX)
    integer          :: n_null = 0
    character(len=8) :: null_label(NULL_MAX)
    real(8)          :: null_resid(NULL_MAX)  ! 診断用に残しておく
    logical          :: null_ready = .false.
    logical          :: null_verbose = .true.

    ! ------------------------------------------------------------------
    !  ★ゼロモードを ARPACK から射影で除去するか (既定 .false.)
    !
    !  【なぜ既定が .false. なのか -- 数値実験の結果】
    !   当初は「ジョルダンブロックが Arnoldi 法を壊すので射影で除去すべき」
    !   と考えて既定を .true. にしていたが、8^3 格子での検証で逆効果で
    !   あることが分かった。
    !
    !   理由: 射影 P = sum |z_k><z_k| はゼロモード z_k 自身しか落とせない。
    !   ジョルダン鎖の相方 w (M w = z を満たす一般化固有ベクトル) は
    !   M' = (I-P)M(I-P) に対して M' w' = 0 を満たす「普通の」固有ベクトルに
    !   変わってしまうが、それは真の M の固有ベクトルではない。結果として
    !   ARPACK は omega=0 の偽モードを返し、生の M に対する残差が O(1) に
    !   なる。実測では NEV=10 のうち 6 本がこの偽モードで埋まり、行列
    !   ベクトル積も 2265 -> 7104 回に増えた。
    !
    !   一方、射影しない場合は omega ~ 0 のモードが「正しい固有ベクトルとして」
    !   返ってくる (残差 1e-14 〜 1e-12)。物理的には自明なモードだが、
    !   後処理で
    !       BdGノルム Int(|u|^2-|v|^2) ~ 0  かつ  ゼロモード部分空間との
    !       重なり ng_w ~ 1
    !   により確実に識別できるので実害がない。
    !
    !   したがって build_null_space は「除去のため」ではなく
    !   「モードを同定するため」に使うのが正しい使い方である。
    !   (シフトインバートを実装すれば話は別だが、行列フリーでは高コスト)
    ! ------------------------------------------------------------------
    logical          :: deflate_null = .false.

contains

    subroutine sbdg_init()
        real(8) :: pi, s2, dx, dy, dz, ksq, u
        integer :: i, j, k, idx

        pi = acos(-1.0d0)
        s2 = sqrt(2.0d0)
        dx = L/nx;  dy = L/ny;  dz = L/nz

        do i=1,nx;  xg(i) = dx*(i-1) - L/2.0d0;  end do
        do j=1,ny;  yg(j) = dy*(j-1) - L/2.0d0;  end do
        do k=1,nz;  zg(k) = dz*(k-1) - L/2.0d0;  end do

        do i=1,nx
            kx(i) = 2.0d0*pi/L * merge(real(i-1,8), real(i-1-nx,8), i<=nx/2+1)
        end do
        do j=1,ny
            ky(j) = 2.0d0*pi/L * merge(real(j-1,8), real(j-1-ny,8), j<=ny/2+1)
        end do
        do k=1,nz
            kz(k) = 2.0d0*pi/L * merge(real(k-1,8), real(k-1-nz,8), k<=nz/2+1)
        end do

        do k=1,nz;  do j=1,ny;  do i=1,nx
            pot(i,j,k) = 0.5d0*(omr**2*(xg(i)**2+yg(j)**2) + omz**2*zg(k)**2)
        end do;  end do;  end do

        do k=1,nz;  do j=1,ny;  do i=1,nx
            idx = (k-1)*nx*ny + (j-1)*nx + i
            ksq = kx(i)**2 + ky(j)**2 + kz(k)**2
            if (ksq < 1.0d-14) then
                dip_kernel(idx) = 0.0d0
            else
                u = sqrt(ksq)*R_cut
                dip_kernel(idx) = 1.0d0 + 3.0d0*cos(u)/u**2 - 3.0d0*sin(u)/u**3
            end if
        end do;  end do;  end do

        call fourier_ini3(nx, ny, nz)

        ! --- スピン1 行列 F_x, F_y, F_z (index 1=+1,2=0,3=-1) ---
        Fmat = cmplx(0.0d0, 0.0d0, 8)
        Fmat(1,1,3) = cmplx( 1.0d0, 0.0d0, 8)
        Fmat(3,3,3) = cmplx(-1.0d0, 0.0d0, 8)
        Fmat(1,2,1) = cmplx(1.0d0/s2, 0.0d0, 8)
        Fmat(2,1,1) = cmplx(1.0d0/s2, 0.0d0, 8)
        Fmat(2,3,1) = cmplx(1.0d0/s2, 0.0d0, 8)
        Fmat(3,2,1) = cmplx(1.0d0/s2, 0.0d0, 8)
        Fmat(1,2,2) = cmplx(0.0d0, -1.0d0/s2, 8)
        Fmat(2,1,2) = cmplx(0.0d0,  1.0d0/s2, 8)
        Fmat(2,3,2) = cmplx(0.0d0, -1.0d0/s2, 8)
        Fmat(3,2,2) = cmplx(0.0d0,  1.0d0/s2, 8)

        if (.not. allocated(nullvec)) allocate(nullvec(ND_BDG, NULL_MAX))
        null_label = '        '
        null_resid = -1.0d0

        print *, "  [sbdg_init] Grid:", nx, "x", ny, "x", nz, "  L=", L
        print '(A,3F10.2)', "  [sbdg_init] c0, c2, gd =", c0_val, c2_val, gd_val
        print '(A,I10)',    "  [sbdg_init] full BdG dimension ND_BDG =", ND_BDG

    end subroutine sbdg_init

end module sbdg_data


! ============================================================================
module sbdg_solver
    use sbdg_data
    use fourier, only: fourier_ini3, forwardfft3d, backwardfft3d
    implicit none

contains

    ! ------------------------------------------------------------------
    !  規格化
    ! ------------------------------------------------------------------
    subroutine normalize(Psi)
        complex(8), intent(inout) :: Psi(nx,ny,nz,ncomp)
        real(8) :: dV, nr
        integer :: a
        dV = (L/nx)*(L/ny)*(L/nz)
        nr = 0.0d0
        do a=1,ncomp
            nr = nr + sum(abs(Psi(:,:,:,a))**2)
        end do
        Psi = Psi / sqrt(nr*dV)
    end subroutine normalize


    ! ------------------------------------------------------------------
    !  一般化された交差スピン密度の双極子畳み込み
    !
    !  chi_i(r) = sum_ab conjg(chiA_a(r)) * (F_i)_ab * chiB_b(r)   (i=x,y,z)
    !  Beff_i(r) = F^{-1}[ Q_ij(k) * F[chi_j](k) ]
    !
    !  【Nyquist面の除外について (2026/07 修正、omega^2版と同一)】
    !   非対角項 3 k_i k_j / |k|^2 は k_i 単独の反転で符号が変わるが、
    !   離散格子の Nyquist 点 (i=nx/2+1 等) は +k と -k を同一視するため
    !   符号が一意に決まらない。この結果カーネルの対称性
    !   Q_ij(r,r') = Q_ji(r',r) が破れ、B演算子の転置対称性 B = B^T が
    !   ~2e-3 のレベルで壊れていた (P-H検証の残差 ~1e-2 として検出)。
    !   Nyquist面をゼロにして回避する。最短波長成分なので物理的寄与は
    !   ほとんどない。DDIのFFT畳み込みでは標準的な処置。
    ! ------------------------------------------------------------------
    subroutine cross_spin_beff(chiA, chiB, Bx, By, Bz)
        complex(8), intent(in)  :: chiA(nx,ny,nz,ncomp), chiB(nx,ny,nz,ncomp)
        complex(8), intent(out) :: Bx(nx,ny,nz), By(nx,ny,nz), Bz(nx,ny,nz)

        complex(8) :: chi_x(nx,ny,nz), chi_y(nx,ny,nz), chi_z(nx,ny,nz)
        complex(8) :: ftx(n3), fty(n3), ftz(n3), tmp(n3)
        complex(8) :: buf(nx,ny,nz)
        real(8) :: ksq, kxh, kyh, kzh, fpi3
        integer :: i, j, k, idx, a, b
        integer, parameter :: nx2=nx/2, ny2=ny/2, nz2=nz/2

        fpi3 = 4.0d0*acos(-1.0d0)/3.0d0

        chi_x = cmplx(0.0d0,0.0d0,8); chi_y = chi_x; chi_z = chi_x
        do b=1,ncomp; do a=1,ncomp
            chi_x = chi_x + conjg(chiA(:,:,:,a))*Fmat(a,b,1)*chiB(:,:,:,b)
            chi_y = chi_y + conjg(chiA(:,:,:,a))*Fmat(a,b,2)*chiB(:,:,:,b)
            chi_z = chi_z + conjg(chiA(:,:,:,a))*Fmat(a,b,3)*chiB(:,:,:,b)
        end do; end do

        buf = cshift(cshift(cshift(chi_x, nx2,1), ny2,2), nz2,3)
        ftx = reshape(buf, [n3]);  call forwardfft3d(ftx)
        buf = cshift(cshift(cshift(chi_y, nx2,1), ny2,2), nz2,3)
        fty = reshape(buf, [n3]);  call forwardfft3d(fty)
        buf = cshift(cshift(cshift(chi_z, nx2,1), ny2,2), nz2,3)
        ftz = reshape(buf, [n3]);  call forwardfft3d(ftz)

        ! Bx
        tmp = cmplx(0.0d0,0.0d0,8)
        do k=1,nz; do j=1,ny; do i=1,nx
            idx = (k-1)*nx*ny + (j-1)*nx + i
            ksq = kx(i)**2+ky(j)**2+kz(k)**2
            if (ksq > 1.0d-14 .and. i /= nx/2+1 .and. j /= ny/2+1 .and. k /= nz/2+1) then
                kxh=kx(i)/sqrt(ksq); kyh=ky(j)/sqrt(ksq); kzh=kz(k)/sqrt(ksq)
                tmp(idx) = fpi3*dip_kernel(idx)*( (3.0d0*kxh*kxh-1.0d0)*ftx(idx) &
                         + 3.0d0*kxh*kyh*fty(idx) + 3.0d0*kxh*kzh*ftz(idx) )
            end if
        end do; end do; end do
        call backwardfft3d(tmp)
        buf = reshape(tmp, [nx,ny,nz])
        Bx = cshift(cshift(cshift(buf, nx2,1), ny2,2), nz2,3)

        ! By
        tmp = cmplx(0.0d0,0.0d0,8)
        do k=1,nz; do j=1,ny; do i=1,nx
            idx = (k-1)*nx*ny + (j-1)*nx + i
            ksq = kx(i)**2+ky(j)**2+kz(k)**2
            if (ksq > 1.0d-14 .and. i /= nx/2+1 .and. j /= ny/2+1 .and. k /= nz/2+1) then
                kxh=kx(i)/sqrt(ksq); kyh=ky(j)/sqrt(ksq); kzh=kz(k)/sqrt(ksq)
                tmp(idx) = fpi3*dip_kernel(idx)*( 3.0d0*kyh*kxh*ftx(idx) &
                         + (3.0d0*kyh*kyh-1.0d0)*fty(idx) + 3.0d0*kyh*kzh*ftz(idx) )
            end if
        end do; end do; end do
        call backwardfft3d(tmp)
        buf = reshape(tmp, [nx,ny,nz])
        By = cshift(cshift(cshift(buf, nx2,1), ny2,2), nz2,3)

        ! Bz
        tmp = cmplx(0.0d0,0.0d0,8)
        do k=1,nz; do j=1,ny; do i=1,nx
            idx = (k-1)*nx*ny + (j-1)*nx + i
            ksq = kx(i)**2+ky(j)**2+kz(k)**2
            if (ksq > 1.0d-14 .and. i /= nx/2+1 .and. j /= ny/2+1 .and. k /= nz/2+1) then
                kxh=kx(i)/sqrt(ksq); kyh=ky(j)/sqrt(ksq); kzh=kz(k)/sqrt(ksq)
                tmp(idx) = fpi3*dip_kernel(idx)*( 3.0d0*kzh*kxh*ftx(idx) &
                         + 3.0d0*kzh*kyh*fty(idx) + (3.0d0*kzh*kzh-1.0d0)*ftz(idx) )
            end if
        end do; end do; end do
        call backwardfft3d(tmp)
        buf = reshape(tmp, [nx,ny,nz])
        Bz = cshift(cshift(cshift(buf, nx2,1), ny2,2), nz2,3)

    end subroutine cross_spin_beff


    ! ------------------------------------------------------------------
    !  基底状態用の局所双極子場
    ! ------------------------------------------------------------------
    subroutine calc_dipole_field_gs(Psi, dip_field)
        complex(8), intent(in)  :: Psi(nx,ny,nz,ncomp)
        complex(8), intent(out) :: dip_field(nx,ny,nz,3,3)
        complex(8) :: Bx(nx,ny,nz), By(nx,ny,nz), Bz(nx,ny,nz)
        integer :: a, b
        call cross_spin_beff(Psi, Psi, Bx, By, Bz)
        dip_field = cmplx(0.0d0,0.0d0,8)
        do b=1,ncomp; do a=1,ncomp
            dip_field(:,:,:,a,b) = gd_val*( Fmat(a,b,1)*Bx + Fmat(a,b,2)*By + Fmat(a,b,3)*Bz )
        end do; end do
    end subroutine calc_dipole_field_gs


    ! ------------------------------------------------------------------
    !  T ステップ (運動エネルギー, split-operator)
    ! ------------------------------------------------------------------
    subroutine step_T(Psi, dt, is_real)
        complex(8), intent(inout) :: Psi(nx,ny,nz,ncomp)
        real(8), intent(in) :: dt
        logical, intent(in) :: is_real
        complex(8) :: buf(nx,ny,nz), buf1d(n3), kfac(n3)
        real(8) :: ksq
        integer :: a, i, j, k, idx
        integer, parameter :: nx2=nx/2, ny2=ny/2, nz2=nz/2

        do k=1,nz; do j=1,ny; do i=1,nx
            idx=(k-1)*nx*ny+(j-1)*nx+i
            ksq = kx(i)**2+ky(j)**2+kz(k)**2
            if (is_real) then
                kfac(idx) = exp(cmplx(0.0d0, -0.5d0*ksq*dt*0.5d0, 8))
            else
                kfac(idx) = cmplx(exp(-0.5d0*ksq*dt*0.5d0), 0.0d0, 8)
            end if
        end do; end do; end do

        do a=1,ncomp
            buf = cshift(cshift(cshift(Psi(:,:,:,a), nx2,1), ny2,2), nz2,3)
            buf1d = reshape(buf, [n3])
            call forwardfft3d(buf1d)
            buf1d = buf1d*kfac
            call backwardfft3d(buf1d)
            buf = reshape(buf1d, [nx,ny,nz])
            Psi(:,:,:,a) = cshift(cshift(cshift(buf, nx2,1), ny2,2), nz2,3)
        end do
    end subroutine step_T


    ! ------------------------------------------------------------------
    !  V ステップ (局所ハミルトニアンの対角化伝搬)
    ! ------------------------------------------------------------------
    subroutine step_V(Psi, dt, is_real)
        complex(8), intent(inout) :: Psi(nx,ny,nz,ncomp)
        real(8), intent(in) :: dt
        logical, intent(in) :: is_real

        real(8)    :: nt(nx,ny,nz), Fzd(nx,ny,nz)
        complex(8) :: Fpd(nx,ny,nz)
        complex(8) :: dip_field(nx,ny,nz,3,3)
        complex(8) :: Hloc(3,3), evec(3,3), ps(3), pe(3)
        real(8)    :: ev(3), s2, s2i, n_local
        integer :: i,j,k

        s2  = sqrt(2.0d0)
        s2i = 1.0d0/sqrt(2.0d0)     ! ★c2 非対角係数 (下の注意書き参照)
        nt  = abs(Psi(:,:,:,1))**2 + abs(Psi(:,:,:,2))**2 + abs(Psi(:,:,:,3))**2
        Fzd = abs(Psi(:,:,:,1))**2 - abs(Psi(:,:,:,3))**2
        Fpd = s2*(conjg(Psi(:,:,:,1))*Psi(:,:,:,2) + conjg(Psi(:,:,:,2))*Psi(:,:,:,3))

        call calc_dipole_field_gs(Psi, dip_field)

        do k=1,nz; do j=1,ny; do i=1,nx
            ps = Psi(i,j,k,:)
            n_local = nt(i,j,k)

            Hloc = cmplx(0.0d0,0.0d0,8)
            ! ==========================================================
            !  ★2026/07 修正: 非対角係数は 0.5 ではなく 1/sqrt(2)
            !
            !  スピン相互作用は E = (c1/2)Int|F|^2 から
            !        H_spin,mn = c1 * sum_nu F_nu (f_nu)_mn
            !  で決まる。対角と非対角の比は f 行列そのもので決まっていて、
            !  規約の自由度はない。
            !        (f_x)_{12} = 1/sqrt2,  (f_y)_{12} = -i/sqrt2
            !     => H(1,2) = c1 (F_x - i F_y)/sqrt2 = c1 F_- /sqrt2
            !  Fpd = sqrt2 (conj(psi_{+1})psi_0 + conj(psi_0)psi_{-1}) = F_+
            !  なので H(1,2) = c1 * conjg(Fpd) * (1/sqrt2)。
            !
            !  以前は 0.5 を使っており、対角 (F_z の係数 1) に対して非対角
            !  だけが 1/sqrt2 = 0.7071 倍弱いという内部矛盾があった。
            !  実際、この係数のまま実時間 GP を走らせると BdG が予言した
            !  成長率と食い違い (gd=18.857 で 1.92 倍)、1/sqrt2 に直すと
            !  5 桁一致した。
            !
            !  ★注意: apply_A / apply_B は Fmat から直接組んでいるので
            !    最初から正しく、この修正の影響を受けない。影響するのは
            !    GP 発展 (step_V, apply_GP_operator) だけである。
            !    polar 状態は F = 0 なので基底状態と mu は変わらない。
            ! ==========================================================
            Hloc(1,2) = c2_val*conjg(Fpd(i,j,k))*s2i
            Hloc(2,1) = conjg(Hloc(1,2))
            Hloc(2,3) = c2_val*conjg(Fpd(i,j,k))*s2i
            Hloc(3,2) = conjg(Hloc(2,3))
            Hloc(1,1) = Hloc(1,1) + c2_val*Fzd(i,j,k) + pot(i,j,k) + c0_val*n_local + Bfield
            Hloc(2,2) = Hloc(2,2) + pot(i,j,k) + c0_val*n_local
            Hloc(3,3) = Hloc(3,3) - c2_val*Fzd(i,j,k) + pot(i,j,k) + c0_val*n_local - Bfield

            Hloc = Hloc + dip_field(i,j,k,:,:)

            call diag3(Hloc, ev, evec)
            pe = matmul(conjg(transpose(evec)), ps)
            if (is_real) then
                pe(1) = pe(1)*exp(cmplx(0.0d0,-ev(1)*dt,8))
                pe(2) = pe(2)*exp(cmplx(0.0d0,-ev(2)*dt,8))
                pe(3) = pe(3)*exp(cmplx(0.0d0,-ev(3)*dt,8))
            else
                pe(1) = pe(1)*cmplx(exp(-ev(1)*dt),0.0d0,8)
                pe(2) = pe(2)*cmplx(exp(-ev(2)*dt),0.0d0,8)
                pe(3) = pe(3)*cmplx(exp(-ev(3)*dt),0.0d0,8)
            end if
            Psi(i,j,k,:) = matmul(evec, pe)
        end do; end do; end do
    end subroutine step_V


    subroutine diag3(A, ev, evec)
        complex(8), intent(in)  :: A(3,3)
        real(8),    intent(out) :: ev(3)
        complex(8), intent(out) :: evec(3,3)
        complex(8) :: work(18)
        real(8)    :: rwork(9)
        integer    :: info
        evec = A
        call zheev('V','L', 3, evec, 3, ev, work, 18, rwork, info)
        if (info /= 0) write(*,'(A,I4)') "  [WARN] ZHEEV info=", info
    end subroutine diag3


    ! ------------------------------------------------------------------
    !  虚時間発展による基底状態探索
    ! ------------------------------------------------------------------
    subroutine ground_state(Psi, dt, maxn, eps, mu_out)
        complex(8), intent(inout) :: Psi(nx,ny,nz,ncomp)
        real(8), intent(in) :: dt, eps
        integer, intent(in) :: maxn
        real(8), intent(out) :: mu_out
        complex(8) :: Pold(nx,ny,nz,ncomp)
        real(8) :: dV, delta
        integer :: nstep, a

        dV = (L/nx)*(L/ny)*(L/nz)
        nstep = 0; delta = eps*10.0d0

        print *, "  [GS] Imaginary-time evolution..."
        do while (delta >= eps .and. nstep < maxn)
            nstep = nstep + 1
            Pold = Psi
            call step_T(Psi, dt, .false.)
            call step_V(Psi, dt, .false.)
            call step_T(Psi, dt, .false.)
            call normalize(Psi)
            if (mod(nstep,1000) == 0) then
                delta = 0.0d0
                do a=1,ncomp
                    delta = delta + sum(abs(Psi(:,:,:,a)-Pold(:,:,:,a))**2)
                end do
                delta = delta*dV/dt
                if (mod(nstep,2000) == 0) then
                    print '(A,I7,A,ES9.2,A,3F7.4)', "    n=",nstep,"  d=",delta,"  pop=", &
                        (sum(abs(Psi(:,:,:,a))**2)*dV, a=1,3)
                end if
            end if
        end do
        print '(A,I7,A,ES9.2)', "  [GS] DONE n=",nstep,"  d=",delta

        mu_out = estimate_mu(Psi)
    end subroutine ground_state


    function estimate_mu(Psi) result(mu)
        complex(8), intent(in) :: Psi(nx,ny,nz,ncomp)
        real(8) :: mu
        complex(8) :: Hpsi(nx,ny,nz,ncomp)
        real(8) :: dV
        integer :: a
        call apply_GP_operator(Psi, Hpsi)
        dV = (L/nx)*(L/ny)*(L/nz)
        mu = 0.0d0
        do a=1,ncomp
            mu = mu + real(sum(conjg(Psi(:,:,:,a))*Hpsi(:,:,:,a)), kind=8)
        end do
        mu = mu*dV
    end function estimate_mu


    subroutine apply_GP_operator(Psi, out)
        complex(8), intent(in)  :: Psi(nx,ny,nz,ncomp)
        complex(8), intent(out) :: out(nx,ny,nz,ncomp)
        complex(8) :: Tpsi(nx,ny,nz,ncomp)
        real(8)    :: nt(nx,ny,nz), Fzd(nx,ny,nz)
        complex(8) :: Fpd(nx,ny,nz), dip_field(nx,ny,nz,3,3)
        real(8) :: s2, s2i
        integer :: a, b

        s2  = sqrt(2.0d0)
        s2i = 1.0d0/sqrt(2.0d0)     ! ★step_V と同じ (0.5 ではない)
        call apply_kinetic(Psi, Tpsi)

        nt  = abs(Psi(:,:,:,1))**2 + abs(Psi(:,:,:,2))**2 + abs(Psi(:,:,:,3))**2
        Fzd = abs(Psi(:,:,:,1))**2 - abs(Psi(:,:,:,3))**2
        Fpd = s2*(conjg(Psi(:,:,:,1))*Psi(:,:,:,2) + conjg(Psi(:,:,:,2))*Psi(:,:,:,3))
        call calc_dipole_field_gs(Psi, dip_field)

        out(:,:,:,1) = Tpsi(:,:,:,1) + (pot + c0_val*nt + Bfield + c2_val*Fzd)*Psi(:,:,:,1) &
                     + c2_val*conjg(Fpd)*s2i*Psi(:,:,:,2)
        out(:,:,:,2) = Tpsi(:,:,:,2) + (pot + c0_val*nt)*Psi(:,:,:,2) &
                     + c2_val*Fpd*s2i*Psi(:,:,:,1) + c2_val*conjg(Fpd)*s2i*Psi(:,:,:,3)
        out(:,:,:,3) = Tpsi(:,:,:,3) + (pot + c0_val*nt - Bfield - c2_val*Fzd)*Psi(:,:,:,3) &
                     + c2_val*Fpd*s2i*Psi(:,:,:,2)

        do b=1,ncomp; do a=1,ncomp
            out(:,:,:,a) = out(:,:,:,a) + dip_field(:,:,:,a,b)*Psi(:,:,:,b)
        end do; end do
    end subroutine apply_GP_operator


    subroutine apply_kinetic(chi, out)
        complex(8), intent(in)  :: chi(nx,ny,nz,ncomp)
        complex(8), intent(out) :: out(nx,ny,nz,ncomp)
        complex(8) :: buf(nx,ny,nz), buf1d(n3)
        integer :: a,i,j,k,idx
        integer, parameter :: nx2=nx/2, ny2=ny/2, nz2=nz/2
        real(8) :: ksq

        do a=1,ncomp
            buf = cshift(cshift(cshift(chi(:,:,:,a), nx2,1), ny2,2), nz2,3)
            buf1d = reshape(buf, [n3])
            call forwardfft3d(buf1d)
            do k=1,nz; do j=1,ny; do i=1,nx
                idx=(k-1)*nx*ny+(j-1)*nx+i
                ksq = kx(i)**2+ky(j)**2+kz(k)**2
                buf1d(idx) = 0.5d0*ksq*buf1d(idx)
            end do; end do; end do
            call backwardfft3d(buf1d)
            buf = reshape(buf1d, [nx,ny,nz])
            out(:,:,:,a) = cshift(cshift(cshift(buf, nx2,1), ny2,2), nz2,3)
        end do
    end subroutine apply_kinetic


    ! ------------------------------------------------------------------
    !  基底状態が求まった後に1度だけ呼ぶ
    ! ------------------------------------------------------------------
    subroutine precompute_gs_fields()
        integer :: a,b,i
        n0_dens = 0.0d0
        do a=1,ncomp
            n0_dens = n0_dens + abs(psi0(:,:,:,a))**2
        end do
        Fpsi0 = cmplx(0.0d0,0.0d0,8)
        do i=1,3
            do a=1,ncomp; do b=1,ncomp
                Fpsi0(:,:,:,a,i) = Fpsi0(:,:,:,a,i) + Fmat(a,b,i)*psi0(:,:,:,b)
            end do; end do
        end do
        call cross_spin_beff(psi0, psi0, Beff_gs_x, Beff_gs_y, Beff_gs_z)
        call build_null_space()
    end subroutine precompute_gs_fields


    ! ==================================================================
    !  ★ここからルートA (u,v直接) 用の追加ルーチン
    ! ==================================================================

    ! ------------------------------------------------------------------
    !  6*n3 ベクトル <-> (u,v) の相互変換
    ! ------------------------------------------------------------------
    subroutine unpack_uv(vec, u, v)
        complex(8), intent(in)  :: vec(ND_BDG)
        complex(8), intent(out) :: u(nx,ny,nz,ncomp), v(nx,ny,nz,ncomp)
        integer :: a, off
        do a=1,ncomp
            off = (a-1)*n3
            u(:,:,:,a) = reshape(vec(off+1:off+n3), [nx,ny,nz])
            off = (ncomp+a-1)*n3
            v(:,:,:,a) = reshape(vec(off+1:off+n3), [nx,ny,nz])
        end do
    end subroutine unpack_uv

    subroutine pack_uv(u, v, vec)
        complex(8), intent(in)  :: u(nx,ny,nz,ncomp), v(nx,ny,nz,ncomp)
        complex(8), intent(out) :: vec(ND_BDG)
        integer :: a, off
        do a=1,ncomp
            off = (a-1)*n3
            vec(off+1:off+n3) = reshape(u(:,:,:,a), [n3])
            off = (ncomp+a-1)*n3
            vec(off+1:off+n3) = reshape(v(:,:,:,a), [n3])
        end do
    end subroutine pack_uv


    ! ------------------------------------------------------------------
    !  ゼロモード部分空間の構築 (旧 build_goldstone_vector の一般化)
    !
    !  候補 G = 1(ゲージ), F_x, F_y, F_z について
    !      z_G = ( G psi0 , -conjg(G psi0) )
    !  を作り、実際に ||M z_G|| / (||z_G|| * ||M||) を測ってゼロモードで
    !  あるものだけを採用する。採用したものを Gram-Schmidt で正規直交化。
    !
    !  符号の確認 (旧版のコメントを一般化):
    !    G=1, psi0実数のとき z = (psi0, -psi0) で
    !    A u + B v = (A-B) psi0 = L_- psi0 = 0  <- GPEの定常条件そのもの。
    !    (psi0, +psi0) では (A+B)psi0 = L_+ psi0 != 0 でゼロモードにならない。
    ! ------------------------------------------------------------------
    subroutine build_null_space()
        complex(8) :: g(nx,ny,nz,ncomp), zc(ND_BDG), Mz(ND_BDG)
        complex(8) :: wrand(ND_BDG)
        real(8), allocatable :: rr(:), ri(:)
        complex(8) :: ov
        real(8) :: rz, rMz, scale_M, nr, tol_eff
        integer :: c, kk, sd_size
        integer, allocatable :: sd(:)
        logical :: accept(NULL_MAX)
        character(len=8), parameter :: cand_name(NULL_MAX) = &
            (/ 'gauge   ', 'F_x     ', 'F_y     ', 'F_z     ' /)

        if (.not. allocated(nullvec)) allocate(nullvec(ND_BDG, NULL_MAX))

        ! --- 演算子のスケール ||M|| をランダムベクトルで見積もる ---
        allocate(rr(ND_BDG), ri(ND_BDG))
        call random_seed(size=sd_size); allocate(sd(sd_size))
        sd = 20260729; call random_seed(put=sd); deallocate(sd)
        call random_number(rr); call random_number(ri)
        wrand = cmplx(rr-0.5d0, ri-0.5d0, 8)
        deallocate(rr, ri)
        call apply_BdG_operator_raw(wrand, Mz)
        scale_M = sqrt(sum(abs(Mz)**2)) / max(sqrt(sum(abs(wrand)**2)), 1.0d-300)

        n_null = 0
        null_label = '        '
        null_resid = -1.0d0
        accept = .false.

        ! --- (1) まず全候補の残差を測る ---
        do c = 1, NULL_MAX
            if (c == 1) then
                g = psi0
            else
                g = Fpsi0(:,:,:,:,c-1)
            end if
            call pack_uv(g, -conjg(g), zc)
            rz = sqrt(sum(abs(zc)**2))
            if (rz < 1.0d-12) cycle                 ! G psi0 = 0 (破れていない)

            call apply_BdG_operator_raw(zc, Mz)
            rMz = sqrt(sum(abs(Mz)**2))
            null_resid(c) = rMz / (rz*max(scale_M,1.0d-300))
        end do

        ! --- (2) 閾値をゲージモードの残差から適応的に決める ---
        !  ゲージ U(1) は凝縮体が存在する限り必ず破れているので、
        !  z_gauge = (psi0, -conjg(psi0)) は解析的に厳密なゼロモード。
        !  その実測残差 = psi0 の GP 収束具合が作る数値的な床。
        !  他の候補がこの床と同程度なら、それも真のゼロモードとみなせる。
        tol_eff = max(NULL_TOL, NULL_TOL_RATIO*max(null_resid(1), 0.0d0))

        ! --- (3) 採用 (ゲージは無条件で採用する) ---
        do c = 1, NULL_MAX
            if (null_resid(c) < 0.0d0) cycle        ! G psi0 = 0 で棄却済み
            if (c == 1 .or. null_resid(c) < tol_eff) then
                accept(c) = .true.
                if (c == 1) then
                    g = psi0
                else
                    g = Fpsi0(:,:,:,:,c-1)
                end if
                call pack_uv(g, -conjg(g), zc)
                rz = sqrt(sum(abs(zc)**2))
                n_null = n_null + 1
                nullvec(:, n_null) = zc / rz
                null_label(n_null) = cand_name(c)
            end if
        end do

        ! --- modified Gram-Schmidt (採用したものだけ) ---
        do c = 1, n_null
            do kk = 1, c-1
                ov = sum(conjg(nullvec(:,kk))*nullvec(:,c))
                nullvec(:,c) = nullvec(:,c) - ov*nullvec(:,kk)
            end do
            nr = sqrt(sum(abs(nullvec(:,c))**2))
            if (nr > 1.0d-10) nullvec(:,c) = nullvec(:,c)/nr
        end do

        null_ready = (n_null > 0)

        if (null_verbose) then
            print '(A)', "     [null space] 対称性由来のゼロモード判定"
            print '(A,ES12.4)', "        ||M|| (random vector estimate) = ", scale_M
            print '(A,ES12.4,A,ES12.4)', "        gauge残差(数値的な床) = ", &
                max(null_resid(1),0.0d0), "   -> 採用閾値 = ", tol_eff
            if (null_resid(1) > 1.0d-6) then
                print '(A)', "        [WARN] ゲージゼロモードの残差が大きい。"// &
                    "psi0 の GP 収束が不十分な可能性 (DT_IMAG / EPS_GS を見直すこと)"
            end if
            do c = 1, NULL_MAX
                if (null_resid(c) < 0.0d0) then
                    print '(A,A8,A)', "        ", cand_name(c), " :  G psi0 = 0  -> 対称性が破れていない (棄却)"
                else
                    print '(A,A8,A,ES12.4,A,L2)', "        ", cand_name(c), &
                        " :  ||Mz||/(||z|| ||M||) = ", null_resid(c), "   accept=", accept(c)
                end if
            end do
            print '(A,I2,A)', "        -> ", n_null, " 本をデフレーションする"
        end if
    end subroutine build_null_space


    ! ------------------------------------------------------------------
    !  ゼロモード部分空間への射影を差し引く
    ! ------------------------------------------------------------------
    subroutine project_out_null(w)
        complex(8), intent(inout) :: w(ND_BDG)
        complex(8) :: ov
        integer :: kk
        if (.not. null_ready) return
        do kk = 1, n_null
            ov = sum(conjg(nullvec(:,kk))*w)
            w = w - ov*nullvec(:,kk)
        end do
    end subroutine project_out_null


    ! ------------------------------------------------------------------
    !  A 演算子
    ! ------------------------------------------------------------------
    subroutine apply_A(chi, out)
        complex(8), intent(in)  :: chi(nx,ny,nz,ncomp)
        complex(8), intent(out) :: out(nx,ny,nz,ncomp)
        complex(8) :: Tchi(nx,ny,nz,ncomp)
        complex(8) :: psidag_chi(nx,ny,nz)
        complex(8) :: Sx(nx,ny,nz), Sy(nx,ny,nz), Sz(nx,ny,nz)
        complex(8) :: psidagFchi(nx,ny,nz,3)
        complex(8) :: Bx(nx,ny,nz), By(nx,ny,nz), Bz(nx,ny,nz)
        integer :: a,b,i

        call apply_kinetic(chi, Tchi)

        psidag_chi = cmplx(0.0d0,0.0d0,8)
        do a=1,ncomp
            psidag_chi = psidag_chi + conjg(psi0(:,:,:,a))*chi(:,:,:,a)
        end do

        Sz = cmplx(abs(psi0(:,:,:,1))**2 - abs(psi0(:,:,:,3))**2, 0.0d0, 8)
        Sx = cmplx(0.0d0,0.0d0,8); Sy = Sx
        do i=1,3
            psidagFchi(:,:,:,i) = cmplx(0.0d0,0.0d0,8)
            do a=1,ncomp; do b=1,ncomp
                psidagFchi(:,:,:,i) = psidagFchi(:,:,:,i) + conjg(psi0(:,:,:,a))*Fmat(a,b,i)*chi(:,:,:,b)
            end do; end do
        end do
        do a=1,ncomp; do b=1,ncomp
            Sx = Sx + conjg(psi0(:,:,:,a))*Fmat(a,b,1)*psi0(:,:,:,b)
            Sy = Sy + conjg(psi0(:,:,:,a))*Fmat(a,b,2)*psi0(:,:,:,b)
        end do; end do

        call cross_spin_beff(psi0, chi, Bx, By, Bz)

        do a=1,ncomp
            out(:,:,:,a) = Tchi(:,:,:,a) + (pot - mu_chem)*chi(:,:,:,a)

            out(:,:,:,a) = out(:,:,:,a) + c0_val*( n0_dens*chi(:,:,:,a) + psi0(:,:,:,a)*psidag_chi )

            do i=1,3
                out(:,:,:,a) = out(:,:,:,a) + c2_val*Fpsi0(:,:,:,a,i)*psidagFchi(:,:,:,i)
            end do
            do b=1,ncomp
                out(:,:,:,a) = out(:,:,:,a) + c2_val*( Sx*Fmat(a,b,1) + Sy*Fmat(a,b,2) + Sz*Fmat(a,b,3) )*chi(:,:,:,b)
            end do

            do b=1,ncomp
                out(:,:,:,a) = out(:,:,:,a) + gd_val*( Beff_gs_x*Fmat(a,b,1) &
                             + Beff_gs_y*Fmat(a,b,2) + Beff_gs_z*Fmat(a,b,3) )*chi(:,:,:,b)
            end do
            out(:,:,:,a) = out(:,:,:,a) + gd_val*( Fpsi0(:,:,:,a,1)*Bx + Fpsi0(:,:,:,a,2)*By + Fpsi0(:,:,:,a,3)*Bz )
        end do

        out(:,:,:,1) = out(:,:,:,1) + Bfield*chi(:,:,:,1)
        out(:,:,:,3) = out(:,:,:,3) - Bfield*chi(:,:,:,3)

    end subroutine apply_A


    ! ------------------------------------------------------------------
    !  B 演算子
    ! ------------------------------------------------------------------
    subroutine apply_B(chi, out)
        complex(8), intent(in)  :: chi(nx,ny,nz,ncomp)
        complex(8), intent(out) :: out(nx,ny,nz,ncomp)
        complex(8) :: psiT_chi(nx,ny,nz)
        complex(8) :: FpsiT_chi(nx,ny,nz,3)
        complex(8) :: Bx(nx,ny,nz), By(nx,ny,nz), Bz(nx,ny,nz)
        integer :: a, i

        psiT_chi = cmplx(0.0d0,0.0d0,8)
        do a=1,ncomp
            psiT_chi = psiT_chi + psi0(:,:,:,a)*chi(:,:,:,a)
        end do

        do i=1,3
            FpsiT_chi(:,:,:,i) = cmplx(0.0d0,0.0d0,8)
            do a=1,ncomp
                FpsiT_chi(:,:,:,i) = FpsiT_chi(:,:,:,i) + Fpsi0(:,:,:,a,i)*chi(:,:,:,a)
            end do
        end do

        call cross_spin_beff(conjg(chi), psi0, Bx, By, Bz)

        do a=1,ncomp
            out(:,:,:,a) = c0_val*psi0(:,:,:,a)*psiT_chi
            do i=1,3
                out(:,:,:,a) = out(:,:,:,a) + c2_val*Fpsi0(:,:,:,a,i)*FpsiT_chi(:,:,:,i)
            end do
            out(:,:,:,a) = out(:,:,:,a) + gd_val*( Fpsi0(:,:,:,a,1)*Bx + Fpsi0(:,:,:,a,2)*By + Fpsi0(:,:,:,a,3)*Bz )
        end do
    end subroutine apply_B


    ! ------------------------------------------------------------------
    !  フル BdG 演算子 (生; デフレーションなし)
    !     M = [[A, B],[-B*, -A*]]
    !  vec = (u_1,u_2,u_3, v_1,v_2,v_3)  複素長さ 6*n3
    ! ------------------------------------------------------------------
    subroutine apply_BdG_operator_raw(vec_in, vec_out)
        complex(8), intent(in)  :: vec_in(ND_BDG)
        complex(8), intent(out) :: vec_out(ND_BDG)
        complex(8) :: u(nx,ny,nz,ncomp), v(nx,ny,nz,ncomp)
        complex(8) :: Au(nx,ny,nz,ncomp), Bv(nx,ny,nz,ncomp)
        complex(8) :: Bu_c(nx,ny,nz,ncomp), Av_c(nx,ny,nz,ncomp)

        call unpack_uv(vec_in, u, v)

        call apply_A(u, Au)
        call apply_B(v, Bv)
        call apply_B(conjg(u), Bu_c)
        call apply_A(conjg(v), Av_c)

        call pack_uv(Au + Bv, -conjg(Bu_c) - conjg(Av_c), vec_out)
    end subroutine apply_BdG_operator_raw


    ! ------------------------------------------------------------------
    !  ARPACK 用コールバック
    !
    !  deflate_null = .false. (既定) : 生の M をそのまま使う。omega ~ 0 の
    !     ゼロモードは正しい固有ベクトルとして返るので、後処理
    !     (BdGノルム ~ 0 かつ ng_w ~ 1) で識別する。
    !  deflate_null = .true.  : M' = (I-P) M (I-P) を使う。ジョルダン鎖の
    !     相方が偽の零固有ベクトルとして残るので、生の M に対する残差列を
    !     必ず確認すること (sbdg_data のコメント参照)。
    ! ------------------------------------------------------------------
    subroutine apply_BdG_operator(vec_in, vec_out)
        complex(8), intent(in)  :: vec_in(ND_BDG)
        complex(8), intent(out) :: vec_out(ND_BDG)
        complex(8) :: w_in(ND_BDG)

        if (deflate_null .and. null_ready) then
            w_in = vec_in
            call project_out_null(w_in)
            call apply_BdG_operator_raw(w_in, vec_out)
            call project_out_null(vec_out)
        else
            call apply_BdG_operator_raw(vec_in, vec_out)
        end if
    end subroutine apply_BdG_operator


    ! ------------------------------------------------------------------
    !  BdGノルム  Int( |u|^2 - |v|^2 ) dV  と  Int( |u|^2 + |v|^2 ) dV
    !
    !  pseudo-Hermiticity から (omega - conjg(omega)) <w|tau_z|w> = 0。
    !    omega 実数 (安定) -> ノルムは非ゼロ、+-1に規格化できる = 準粒子
    !    omega 複素 (不安定) / ゼロモード -> ノルムは厳密にゼロ
    ! ------------------------------------------------------------------
    subroutine bdg_norm_uv(u, v, tz_norm, tot_norm)
        complex(8), intent(in)  :: u(nx,ny,nz,ncomp), v(nx,ny,nz,ncomp)
        real(8),    intent(out) :: tz_norm, tot_norm
        real(8) :: dV, su, sv
        dV = (L/nx)*(L/ny)*(L/nz)
        su = sum(abs(u)**2)*dV
        sv = sum(abs(v)**2)*dV
        tz_norm  = su - sv
        tot_norm = su + sv
    end subroutine bdg_norm_uv


    ! ------------------------------------------------------------------
    !  2 つのモードの間の「交差 tau_z ノルム」
    !
    !      C_BA = Int ( u_B^dagger u_A  -  v_B^dagger v_A ) dV
    !
    !  【なぜ必要か: Kawaguchi-Ueda Phys.Rep.520 (2012) Sec.5.5】
    !
    !   通常の (実固有値の) モードは Eq.(229) の規格化条件
    !        u^dag u - v^dag v = 1
    !   を満たし、これが「準粒子 1 個」の意味になる。ところが固有値が
    !   複素になる (動的不安定) と Eq.(340) により
    !        u_a^dag u_a - v_a^dag v_a = 0
    !   となり、自分自身との tau_z ノルムが厳密にゼロになってしまう。
    !   つまりそのままでは準粒子として数えられない。
    !
    !   KU はこれを Eq.(341),(343) で解決している。複素固有値は必ず
    !   E_b = conjg(E_a) という「複素共役の対」で現れるので、対の相手との
    !   交差ノルム
    !        u_b^dag u_a - v_b^dag v_a = 1
    !   を規格化条件に使う。この量がゼロでなければ、Eq.(344),(345) の
    !   組み替えによって正準交換関係を満たす準粒子を定義できる。
    !
    !  【注意: 2 種類の「相手」を混同しないこと】
    !    * particle-hole の相手 : 固有値 -conjg(omega) を持つモード。
    !        omega = i*gamma (純虚数) のときは -conjg(i*gamma) = i*gamma
    !        なので「自分自身」が相手になる。
    !    * 複素共役の相手       : 固有値 conjg(omega) を持つモード。
    !        omega = i*gamma のときは -i*gamma のモード。ここで使うのはこちら。
    !
    !  実固有値のモードでは conjg(omega) = omega なので相手は自分自身になり、
    !  C_AA は通常の tau_z ノルム (+-1) に一致する。したがってこのルーチンは
    !  安定モードと不安定モードを統一的に扱える。
    ! ------------------------------------------------------------------
    subroutine cross_tz_norm(vecA, vecB, cval)
        complex(8), intent(in)  :: vecA(ND_BDG)   ! モード A の固有ベクトル
        complex(8), intent(in)  :: vecB(ND_BDG)   ! モード B (複素共役の相手)
        complex(8), intent(out) :: cval           ! C_BA (複素数)

        complex(8) :: uA(nx,ny,nz,ncomp), vA(nx,ny,nz,ncomp)
        complex(8) :: uB(nx,ny,nz,ncomp), vB(nx,ny,nz,ncomp)
        real(8) :: dVol

        dVol = (L/nx)*(L/ny)*(L/nz)

        ! 6*n3 の1本のベクトルを (u_{+1},u_0,u_{-1}) と (v_{+1},v_0,v_{-1}) に分ける
        call unpack_uv(vecA, uA, vA)
        call unpack_uv(vecB, uB, vB)

        ! tau_z = diag(1,-1) を挟んだ内積。u 側は +、v 側は - で足す。
        ! sum(...) は 4 次元配列 (nx,ny,nz,ncomp) 全体の総和なので、
        ! 3 つのスピン成分と全格子点をまとめて足していることになる。
        cval = ( sum(conjg(uB)*uA) - sum(conjg(vB)*vA) )*dVol
    end subroutine cross_tz_norm

    ! ------------------------------------------------------------------
    !  モードの規格化
    !    |tau_zノルム| が有意なら  Int(|u|^2-|v|^2) = +-1
    !    ゼロなら (不安定モード・ゼロモード)  Int(|u|^2+|v|^2) = 1
    ! ------------------------------------------------------------------
    subroutine normalize_bdg_mode(u, v, is_zeronorm)
        complex(8), intent(inout) :: u(nx,ny,nz,ncomp), v(nx,ny,nz,ncomp)
        logical, intent(out) :: is_zeronorm
        real(8) :: tz, tot, s
        call bdg_norm_uv(u, v, tz, tot)
        is_zeronorm = ( abs(tz) < 1.0d-8*max(tot,1.0d-300) )
        if (is_zeronorm) then
            s = 1.0d0/sqrt(max(tot, 1.0d-300))
        else
            s = 1.0d0/sqrt(abs(tz))
        end if
        u = s*u;  v = s*v
    end subroutine normalize_bdg_mode


    ! ------------------------------------------------------------------
    !  角運動量量子数 q = m_J とその標準偏差
    !
    !    is_u = .true.  :  J = L_z + F_z        (u 成分に作用させる)
    !    is_u = .false. :  J = -( L_z - F_z )   (v 成分に作用させる)
    !
    !  標準偏差 sd が 0 に近いほど、そのモードが m_J の固有状態として
    !  きれいに立っていることを意味する。縮退が数値的に混ざっていると
    !  sd が有意に大きくなるので、信頼度の指標として使える。
    ! ------------------------------------------------------------------
    ! ------------------------------------------------------------------
    !  角運動量量子数 kappa = m_J とその標準偏差
    !
    !  ★符号規約 (Huhtamaki & Kuopanportti, PRA 84, 043638 (2011) Eqs.(5),(6)
    !    と同じ)。同一モードの u と v で Sz の符号が逆になる:
    !
    !      u_kappa(r,phi) = e^{ i (kappa - Sz) phi } u_kappa(r)
    !      v_kappa(r,phi) = e^{ i (kappa + Sz) phi } v_kappa(r)
    !
    !    すなわち成分ごとの巻き数は
    !      m_L(u, a) = kappa - m_F(a)      (m_F = +1, 0, -1)
    !      m_L(v, a) = m_F(a) - kappa
    !    なので
    !      kappa =  < L_z + F_z >_u
    !      kappa = -< L_z - F_z >_v
    !    となり、v には符号を反転した組み合わせを作用させる。
    !
    !    (2026/07 のある時点で v 側も L_z+F_z に変更したが、それは位相図から
    !     巻き方向を読み違えた誤りだった。確定していたモードは全て kappa=0 で
    !     符号の区別がつかず、kappa/=0 に見えたモードは縮退混合 (sd_u ~ 1-2)
     !     で値自体に意味がなかったため、データからは判定できていなかった。)
    !
    !  標準偏差 sd が 0 に近いほど m_J の固有状態としてきれいに立っている。
    !  縮退が数値的に混ざっていると sd が有意に大きくなるので信頼度の指標になる。
    ! ------------------------------------------------------------------
    subroutine mode_qz(chi, is_u, q, sd)
        complex(8), intent(in)  :: chi(nx,ny,nz,ncomp)
        logical,    intent(in)  :: is_u
        real(8),    intent(out) :: q, sd
        complex(8) :: Lzc(nx,ny,nz,ncomp), Jc(nx,ny,nz,ncomp)
        real(8) :: nrm, q2

        nrm = sum(abs(chi)**2)
        if (nrm < 1.0d-300) then
            q = 0.0d0; sd = 0.0d0; return
        end if

        call apply_Lz(chi, Lzc)
        if (is_u) then
            ! J = L_z + F_z
            Jc(:,:,:,1) = Lzc(:,:,:,1) + chi(:,:,:,1)
            Jc(:,:,:,2) = Lzc(:,:,:,2)
            Jc(:,:,:,3) = Lzc(:,:,:,3) - chi(:,:,:,3)
        else
            ! J = -( L_z - F_z )
            Jc(:,:,:,1) = -( Lzc(:,:,:,1) - chi(:,:,:,1) )
            Jc(:,:,:,2) = -( Lzc(:,:,:,2) )
            Jc(:,:,:,3) = -( Lzc(:,:,:,3) + chi(:,:,:,3) )
        end if

        q  = real(sum(conjg(chi)*Jc), kind=8)/nrm
        q2 = sum(abs(Jc)**2)/nrm
        sd = sqrt(max(0.0d0, q2 - q*q))
    end subroutine mode_qz


    ! ------------------------------------------------------------------
    !  各スピン成分の「符号付き」方位角巻き数 m_L と重み
    !
    !  ルートAの u は複素なので、c_{-m} = conj(c_m) という実数場の制約が
    !  なく、+m と -m を分離できる。これが omega^2 定式化との決定的な差。
    !
    !  出力:
    !    mL(a)  : 成分 a (=1,2,3 <-> m_F=+1,0,-1) の支配的な符号付き m_L
    !    wgt(a) : 成分 a の人口比 (u のみで評価)
    !
    !  m_J が確定していれば  mL(1)=q-1, mL(2)=q, mL(3)=q+1  になるはず。
    !  特に q=0 のモードでは mL(1)=-1, mL(3)=+1 となり、m_F=+1 成分と
    !  m_F=-1 成分が逆向きに巻く(逆巻き構造)ことが直接読み取れる。
    ! ------------------------------------------------------------------
    subroutine winding_spectrum(u, mL, wgt, verbose)
        complex(8), intent(in)  :: u(nx,ny,nz,ncomp)
        integer,    intent(out) :: mL(ncomp)
        real(8),    intent(out) :: wgt(ncomp)
        logical,    intent(in), optional :: verbose

        integer, parameter :: n_phi=64, n_rho=16, m_max=4
        real(8) :: pi, dphi, rho, phi, xi, yi, wx, wy
        complex(8) :: psi_val, c_m(-m_max:m_max)
        real(8) :: power(-m_max:m_max)
        real(8) :: dx_loc, dy_loc, rho_max, dV, tot
        integer :: ip, ir, iz, m, ix0, iy0, a, m_sig

        dV = (L/nx)*(L/ny)*(L/nz)
        do a=1,ncomp
            wgt(a) = sum(abs(u(:,:,:,a))**2)*dV
        end do
        tot = sum(wgt)
        if (tot > 1.0d-300) wgt = wgt/tot

        pi = acos(-1.0d0); dphi = 2.0d0*pi/n_phi
        dx_loc = L/nx; dy_loc = L/ny
        rho_max = min(1.3d0*sqrt(max(2.0d0*mu_chem, 0.5d0)), 0.45d0*L)

        do a = 1, ncomp
            power = 0.0d0
            do iz=1,nz
                do ir=1,n_rho
                    rho = rho_max*real(ir,8)/real(n_rho,8)
                    c_m = cmplx(0.0d0, 0.0d0, 8)
                    do ip=1,n_phi
                        phi = dphi*real(ip-1,8)
                        xi = rho*cos(phi); yi = rho*sin(phi)
                        ix0 = int((xi+L/2.0d0)/dx_loc)+1
                        iy0 = int((yi+L/2.0d0)/dy_loc)+1
                        if (ix0<1 .or. ix0>=nx .or. iy0<1 .or. iy0>=ny) then
                            psi_val = cmplx(0.0d0, 0.0d0, 8)
                        else
                            wx = (xi+L/2.0d0)/dx_loc - real(ix0-1,8)
                            wy = (yi+L/2.0d0)/dy_loc - real(iy0-1,8)
                            psi_val = (1.0d0-wx)*(1.0d0-wy)*u(ix0,  iy0,  iz,a) &
                                    +       wx *(1.0d0-wy)*u(ix0+1,iy0,  iz,a) &
                                    + (1.0d0-wx)*      wy *u(ix0,  iy0+1,iz,a) &
                                    +       wx *       wy *u(ix0+1,iy0+1,iz,a)
                        end if
                        do m=-m_max, m_max
                            c_m(m) = c_m(m) + psi_val*exp(cmplx(0.0d0, -real(m,8)*phi, 8))*dphi
                        end do
                    end do
                    do m=-m_max, m_max
                        power(m) = power(m) + rho*(abs(c_m(m))**2)
                    end do
                end do
            end do

            ! ★ 畳み込まず、符号付きのまま最大パワーの m を採用する
            m_sig = -m_max
            do m=-m_max+1, m_max
                if (power(m) > power(m_sig)) m_sig = m
            end do
            mL(a) = m_sig

            if (present(verbose)) then
                if (verbose .and. wgt(a) > 1.0d-3) then
                    print '(A,I2,A,9(1X,ES9.2))', "          [winding] comp=", a, &
                        "  power(m=-4..+4) =", (power(m), m=-m_max,m_max)
                end if
            end if
        end do
    end subroutine winding_spectrum


    ! ==================================================================
    !  ★ここまでルートA用の追加ルーチン
    ! ==================================================================


    ! ------------------------------------------------------------------
    !  モード分類 (omega^2版から流用。|m| のみを返す)
    ! ------------------------------------------------------------------
    subroutine classify_mode(u, v, m_out, parity_out, dominant_comp, mag_weight, verbose)
        complex(8), intent(in)  :: u(nx,ny,nz,ncomp), v(nx,ny,nz,ncomp)
        integer, intent(out) :: m_out, parity_out, dominant_comp
        real(8), intent(out) :: mag_weight
        logical, intent(in), optional :: verbose
        real(8) :: popsum(ncomp)
        integer, parameter :: n_phi=64, n_rho=16, m_max=4
        real(8) :: pi, dphi, rho, phi, xi, yi, wx, wy
        complex(8) :: psi_val, c_m(-m_max:m_max)
        real(8) :: power(-m_max:m_max), power_folded(0:m_max)
        real(8) :: pow_even, pow_odd, dx_loc, dy_loc, rho_max, dV
        complex(8) :: f_top, f_bot
        integer :: ip, ir, iz, m, ix0, iy0, a

        dV = (L/nx)*(L/ny)*(L/nz)
        do a=1,ncomp
            popsum(a) = sum(abs(u(:,:,:,a))**2 + abs(v(:,:,:,a))**2)*dV
        end do
        dominant_comp = 1
        do a=2,ncomp
            if (popsum(a) > popsum(dominant_comp)) dominant_comp = a
        end do
        if (sum(popsum) > 1.0d-300) then
            mag_weight = (popsum(1)+popsum(3)) / sum(popsum)
        else
            mag_weight = 0.0d0
        end if

        pi = acos(-1.0d0); dphi = 2.0d0*pi/n_phi
        dx_loc = L/nx; dy_loc = L/ny
        rho_max = min(1.3d0*sqrt(max(2.0d0*mu_chem, 0.5d0)), 0.45d0*L)
        power = 0.0d0
        do iz=1,nz
            do ir=1,n_rho
                rho = rho_max*real(ir,8)/real(n_rho,8)
                c_m = cmplx(0.0d0, 0.0d0, 8)
                do ip=1,n_phi
                    phi = dphi*real(ip-1,8)
                    xi = rho*cos(phi); yi = rho*sin(phi)
                    ix0 = int((xi+L/2.0d0)/dx_loc)+1
                    iy0 = int((yi+L/2.0d0)/dy_loc)+1
                    if (ix0<1 .or. ix0>=nx .or. iy0<1 .or. iy0>=ny) then
                        psi_val = cmplx(0.0d0, 0.0d0, 8)
                    else
                        wx = (xi+L/2.0d0)/dx_loc - real(ix0-1,8)
                        wy = (yi+L/2.0d0)/dy_loc - real(iy0-1,8)
                        psi_val = (1.0d0-wx)*(1.0d0-wy)*u(ix0,  iy0,  iz,dominant_comp) &
                                +       wx *(1.0d0-wy)*u(ix0+1,iy0,  iz,dominant_comp) &
                                + (1.0d0-wx)*      wy *u(ix0,  iy0+1,iz,dominant_comp) &
                                +       wx *       wy *u(ix0+1,iy0+1,iz,dominant_comp)
                    end if
                    do m=-m_max, m_max
                        c_m(m) = c_m(m) + psi_val*exp(cmplx(0.0d0, -real(m,8)*phi, 8))*dphi
                    end do
                end do
                do m=-m_max, m_max
                    power(m) = power(m) + rho*(abs(c_m(m))**2)
                end do
            end do
        end do

        if (present(verbose)) then
            if (verbose) then
                print '(A)', "        [m-decomposition] power(+m) vs power(-m):"
                do m=1,m_max
                    if (power(m)+power(-m) > 1.0d-300) then
                        print '(A,I2,A,ES12.4,A,ES12.4,A,ES10.2)', &
                            "          m=", m, ":  power(+m)=", power(m), &
                            "  power(-m)=", power(-m), &
                            "   非対称度|P(+)-P(-)|/(P(+)+P(-))=", &
                            abs(power(m)-power(-m))/(power(m)+power(-m))
                    end if
                end do
                print '(A,ES12.4)', "          m=0 :  power(0)=", power(0)
            end if
        end if

        power_folded(0) = power(0)
        do m=1,m_max
            power_folded(m) = power(m) + power(-m)
        end do
        m_out = 0
        do m=1,m_max
            if (power_folded(m) > power_folded(m_out)) m_out = m
        end do

        pow_even=0.0d0; pow_odd=0.0d0
        do iz=1,nz/2
            f_top = u(nx/2,ny/2,iz,dominant_comp)
            f_bot = u(nx/2,ny/2,nz+1-iz,dominant_comp)
            pow_even = pow_even + abs(f_top+f_bot)**2
            pow_odd  = pow_odd  + abs(f_top-f_bot)**2
        end do
        parity_out = merge(1,-1, pow_even>=pow_odd)

    end subroutine classify_mode


    ! ------------------------------------------------------------------
    !  apply_Lz: L_z = -i ( x d/dy - y d/dx )
    ! ------------------------------------------------------------------
    subroutine apply_Lz(fin, fout)
        complex(8), intent(in)  :: fin(nx,ny,nz,ncomp)
        complex(8), intent(out) :: fout(nx,ny,nz,ncomp)
        complex(8) :: tmp(n3), buf(nx,ny,nz)
        complex(8) :: dfdx(nx,ny,nz), dfdy(nx,ny,nz)
        integer :: a, i, j, k, idx
        integer, parameter :: nx2=nx/2, ny2=ny/2, nz2=nz/2

        do a = 1, ncomp
            ! ---- d/dx ----
            buf = cshift(cshift(cshift(fin(:,:,:,a), nx2,1), ny2,2), nz2,3)
            tmp = reshape(buf, [n3])
            call forwardfft3d(tmp)
            do k=1,nz; do j=1,ny; do i=1,nx
                idx = (k-1)*nx*ny + (j-1)*nx + i
                ! Nyquist 面は1階微分に対して符号が不定なのでゼロにする
                if (i == nx/2+1) then
                    tmp(idx) = cmplx(0.0d0,0.0d0,8)
                else
                    tmp(idx) = tmp(idx) * cmplx(0.0d0, kx(i), 8)
                end if
            end do; end do; end do
            call backwardfft3d(tmp)
            buf = reshape(tmp, [nx,ny,nz])
            dfdx = cshift(cshift(cshift(buf, nx2,1), ny2,2), nz2,3)

            ! ---- d/dy ----
            buf = cshift(cshift(cshift(fin(:,:,:,a), nx2,1), ny2,2), nz2,3)
            tmp = reshape(buf, [n3])
            call forwardfft3d(tmp)
            do k=1,nz; do j=1,ny; do i=1,nx
                idx = (k-1)*nx*ny + (j-1)*nx + i
                if (j == ny/2+1) then
                    tmp(idx) = cmplx(0.0d0,0.0d0,8)
                else
                    tmp(idx) = tmp(idx) * cmplx(0.0d0, ky(j), 8)
                end if
            end do; end do; end do
            call backwardfft3d(tmp)
            buf = reshape(tmp, [nx,ny,nz])
            dfdy = cshift(cshift(cshift(buf, nx2,1), ny2,2), nz2,3)

            ! ---- L_z = -i ( x d/dy - y d/dx ) ----
            do k=1,nz; do j=1,ny; do i=1,nx
                fout(i,j,k,a) = cmplx(0.0d0,-1.0d0,8) * &
                    ( xg(i)*dfdy(i,j,k) - yg(j)*dfdx(i,j,k) )
            end do; end do; end do
        end do
    end subroutine apply_Lz


    ! ------------------------------------------------------------------
    !  classify_mode_chiral (omega^2版から流用; mF=+1, -1 の符号付きm)
    ! ------------------------------------------------------------------
    subroutine classify_mode_chiral(u, v, m_plus1, m_minus1, &
                                     pop_plus1_frac, pop_minus1_frac)
        complex(8), intent(in)  :: u(nx,ny,nz,ncomp), v(nx,ny,nz,ncomp)
        integer, intent(out) :: m_plus1, m_minus1
        real(8), intent(out) :: pop_plus1_frac, pop_minus1_frac
        integer :: mL(ncomp)
        real(8) :: wgt(ncomp), popsum(ncomp), pop_total, dV
        integer :: a

        call winding_spectrum(u, mL, wgt)
        m_plus1  = mL(1)
        m_minus1 = mL(3)

        dV = (L/nx)*(L/ny)*(L/nz)
        do a=1,ncomp
            popsum(a) = sum(abs(u(:,:,:,a))**2 + abs(v(:,:,:,a))**2)*dV
        end do
        pop_total = sum(popsum)
        if (pop_total > 1.0d-300) then
            pop_plus1_frac  = popsum(1) / pop_total
            pop_minus1_frac = popsum(3) / pop_total
        else
            pop_plus1_frac  = 0.0d0
            pop_minus1_frac = 0.0d0
        end if
    end subroutine classify_mode_chiral


    ! ====================================================================
    !  ルートB (omega^2 定式化) 用ルーチン。互換性のため残してある。
    !  spinor_bdg_main_omega2.f90 はこのファイルに対してもビルドできる。
    ! ====================================================================

    subroutine apply_Lminus(freal, outreal)
        real(8), intent(in)  :: freal(nx,ny,nz,ncomp)
        real(8), intent(out) :: outreal(nx,ny,nz,ncomp)
        complex(8) :: fc(nx,ny,nz,ncomp), Af(nx,ny,nz,ncomp), Bf(nx,ny,nz,ncomp)
        fc = cmplx(freal, 0.0d0, 8)
        call apply_A(fc, Af)
        call apply_B(fc, Bf)
        outreal = real(Af - Bf, kind=8)
    end subroutine apply_Lminus

    subroutine apply_Lplus(freal, outreal)
        real(8), intent(in)  :: freal(nx,ny,nz,ncomp)
        real(8), intent(out) :: outreal(nx,ny,nz,ncomp)
        complex(8) :: fc(nx,ny,nz,ncomp), Af(nx,ny,nz,ncomp), Bf(nx,ny,nz,ncomp)
        fc = cmplx(freal, 0.0d0, 8)
        call apply_A(fc, Af)
        call apply_B(fc, Bf)
        outreal = real(Af + Bf, kind=8)
    end subroutine apply_Lplus

    subroutine apply_M2_operator(vec_in, vec_out)
        real(8), intent(in)  :: vec_in(3*n3)
        real(8), intent(out) :: vec_out(3*n3)
        real(8) :: f(nx,ny,nz,ncomp), Lp_f(nx,ny,nz,ncomp), out3(nx,ny,nz,ncomp)
        integer :: a, off
        do a=1,ncomp
            off = (a-1)*n3
            f(:,:,:,a) = reshape(vec_in(off+1:off+n3), [nx,ny,nz])
        end do
        call apply_Lplus(f, Lp_f)
        call apply_Lminus(Lp_f, out3)
        do a=1,ncomp
            off = (a-1)*n3
            vec_out(off+1:off+n3) = reshape(out3(:,:,:,a), [n3])
        end do
    end subroutine apply_M2_operator

end module sbdg_solver
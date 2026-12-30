// Independent zero-dependency ISO C++17 cross-check for PC-2384 Theorems 1-5.
// Build: g++ -std=c++17 -O2 -Wall -Wextra -Werror cpp/crosscheck.cpp -o /tmp/pc2384_cc
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <regex>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

constexpr long double kTol = 1e-10L;

long double ln2_ld() {
    static const long double v = std::log(2.0L);
    return v;
}

long double log2_ld(long double x) {
    return std::log(x) / ln2_ld();
}

long double h2_ld(long double x) {
    if (x <= 0.0L || x >= 1.0L) return 0.0L;
    return -(x * std::log(x) + (1.0L - x) * std::log(1.0L - x)) / ln2_ld();
}

long double g_ld(long double x) {
    if (x <= 0.0L) return 0.0L;
    return (1.0L + x) * h2_ld(x / (1.0L + x));
}

long double D2_ld(long double x, long double y) {
    long double r = 0.0L;
    if (x > 0.0L) r += x * std::log(x / y);
    long double ox = 1.0L - x;
    long double oy = 1.0L - y;
    if (ox > 0.0L) r += ox * std::log(ox / oy);
    return r / ln2_ld();
}

long double delta_cmi_ld(long double iota) {
    if (iota <= 0.0L) return 0.0L;
    long double b1 = 1.0L;
    long double b2 = std::sqrt(0.5L * ln2_ld() * iota);
    long double b3 = std::sqrt(-std::expm1(-ln2_ld() * iota));
    return std::min(b1, std::min(b2, b3));
}

long double kappa_ss_ld(long double delta, int d) {
    if (delta <= 0.0L) return 0.0L;
    const long double x = delta / (1.0L + delta);
    const long double sx = std::sqrt(x);
    const long double e = std::exp(1.0L);
    const long double pi = std::acos(-1.0L);
    const long double logd = log2_ld(static_cast<long double>(d));
    const long double cx =
        pi * sx * log2_ld(4.0L * e * static_cast<long double>(d) / sx) +
        1.5L * x * logd - 0.75L * x * log2_ld(16.0L * e / x);
    return delta * logd + (1.0L + delta) * cx;
}

std::string read_file(const std::string& path) {
    std::ifstream ifs(path);
    if (!ifs) throw std::runtime_error("Cannot open " + path);
    std::ostringstream oss;
    oss << ifs.rdbuf();
    return oss.str();
}

long double extract_num_after_key(const std::string& text, const std::string& key) {
    const std::string pat = "\"" + key + "\"\\s*:\\s*\"?([-+0-9.eE]+)\"?";
    std::regex re(pat);
    std::smatch m;
    if (!std::regex_search(text, m, re)) {
        throw std::runtime_error("Missing key in JSON: " + key);
    }
    return std::stold(m[1].str());
}

void require(bool ok, const std::string& msg) {
    if (!ok) throw std::runtime_error("C++17 CHECK FAILED: " + msg);
}

// --- Theorem 1: exact 64x64 permutation operators S, T, W and theta* ---
using Mat64 = std::array<std::array<int, 64>, 64>;

int apply_L0(int z) {
    const int z1 = (z >> 2) & 1;
    const int z2 = (z >> 1) & 1;
    // L0 z = (0, z1, z2)
    return (z1 << 1) | z2;
}

int apply_L1(int z) {
    const int z3 = z & 1;
    // L1 z = (z3, 0, 0)
    return z3 << 2;
}

Mat64 build_perm64(int (*fn)(int)) {
    Mat64 U{};
    for (int a = 0; a < 8; ++a) {
        for (int b = 0; b < 8; ++b) {
            const int s = fn(a ^ b);
            const int a2 = a ^ s;
            const int b2 = b ^ s;
            U[static_cast<std::size_t>(a2 * 8 + b2)][static_cast<std::size_t>(a * 8 + b)] = 1;
        }
    }
    return U;
}

Mat64 pt_bob64(const Mat64& M) {
    Mat64 R{};
    for (int a = 0; a < 8; ++a) {
        for (int b = 0; b < 8; ++b) {
            for (int ap = 0; ap < 8; ++ap) {
                for (int bp = 0; bp < 8; ++bp) {
                    R[static_cast<std::size_t>(a * 8 + bp)][static_cast<std::size_t>(ap * 8 + b)] =
                        M[static_cast<std::size_t>(a * 8 + b)][static_cast<std::size_t>(ap * 8 + bp)];
                }
            }
        }
    }
    return R;
}

Mat64 mul64(const Mat64& A, const Mat64& B) {
    Mat64 C{};
    for (std::size_t i = 0; i < 64; ++i) {
        for (std::size_t k = 0; k < 64; ++k) {
            if (A[i][k] == 0) continue;
            for (std::size_t j = 0; j < 64; ++j) {
                C[i][j] += A[i][k] * B[k][j];
            }
        }
    }
    return C;
}

Mat64 transp64(const Mat64& A) {
    Mat64 T{};
    for (std::size_t i = 0; i < 64; ++i) {
        for (std::size_t j = 0; j < 64; ++j) {
            T[j][i] = A[i][j];
        }
    }
    return T;
}

long double check_t1(const std::string& data_dir) {
    const std::string j = read_file(data_dir + "/results_t1.json");
    const Mat64 S = build_perm64(apply_L0);
    const Mat64 T = build_perm64(apply_L1);
    const Mat64 W = build_perm64([](int z) { return apply_L0(z) ^ apply_L1(z); });
    const Mat64 ST = mul64(S, T);
    const Mat64 TS = mul64(T, S);
    const Mat64 SS = mul64(S, S);
    const Mat64 TT = mul64(T, T);
    for (std::size_t i = 0; i < 64; ++i) {
        for (std::size_t k = 0; k < 64; ++k) {
            const int id = (i == k) ? 1 : 0;
            require(SS[i][k] == id, "S^2 == I");
            require(TT[i][k] == id, "T^2 == I");
            require(ST[i][k] == TS[i][k], "ST == TS");
            require(ST[i][k] == W[i][k], "ST == W");
        }
    }
    const Mat64 SG = pt_bob64(S);
    const Mat64 TG = pt_bob64(T);
    const Mat64 WG = pt_bob64(W);
    const Mat64 SG2 = mul64(SG, transp64(SG));
    const Mat64 TG2 = mul64(TG, transp64(TG));
    for (std::size_t i = 0; i < 64; ++i) {
        for (std::size_t k = 0; k < 64; ++k) {
            const int id = (i == k) ? 1 : 0;
            require(SG2[i][k] == id, "SG unitary");
            require(TG2[i][k] == id, "TG unitary");
        }
    }
    // Check M = WG^T WG == 2 * abs_WG, with abs_WG^2 == M, Tr(abs_WG) == 32, and ((abs_WG)^PT)^2 == I
    const Mat64 M = mul64(transp64(WG), WG);
    Mat64 absW{};
    int tr_absW = 0;
    for (std::size_t i = 0; i < 64; ++i) {
        for (std::size_t k = 0; k < 64; ++k) {
            require(M[i][k] % 2 == 0, "M even entries");
            absW[i][k] = M[i][k] / 2;
        }
        tr_absW += absW[i][i];
    }
    const Mat64 absW2 = mul64(absW, absW);
    const Mat64 absW_pt = pt_bob64(absW);
    const Mat64 absW_pt2 = mul64(absW_pt, absW_pt);
    for (std::size_t i = 0; i < 64; ++i) {
        for (std::size_t k = 0; k < 64; ++k) {
            require(absW2[i][k] == M[i][k], "|W^Gamma|^2 == WG^T WG");
            require(absW_pt2[i][k] == ((i == k) ? 1 : 0), "(|W^Gamma|)^Gamma involutory");
        }
    }
    require(tr_absW == 32, "Tr(|W^Gamma|) == 32");

    // Partial trace over Bob: Tr_B(S) = 2 I_8, Tr_B(T) = 4 I_8, Tr_B(W) = I_8
    for (int a = 0; a < 8; ++a) {
        for (int ap = 0; ap < 8; ++ap) {
            int sS = 0, sT = 0, sW = 0;
            for (int b = 0; b < 8; ++b) {
                sS += S[static_cast<std::size_t>(a * 8 + b)][static_cast<std::size_t>(ap * 8 + b)];
                sT += T[static_cast<std::size_t>(a * 8 + b)][static_cast<std::size_t>(ap * 8 + b)];
                sW += W[static_cast<std::size_t>(a * 8 + b)][static_cast<std::size_t>(ap * 8 + b)];
            }
            require(sS == ((a == ap) ? 2 : 0), "Tr_B(S) == 2 I_8");
            require(sT == ((a == ap) ? 4 : 0), "Tr_B(T) == 4 I_8");
            require(sW == ((a == ap) ? 1 : 0), "Tr_B(W) == I_8");
        }
    }

    // (7/8)^32 < 1/64
    long double r78 = std::pow(7.0L / 8.0L, 32.0L);
    long double r78_py = extract_num_after_key(j, "r78_pow_32");
    long double max_err = std::fabsl(r78 - r78_py);

    // Optimal theta* and c* for alpha_exact = 18 / log2(8/7)
    // Exact root of (3a - 2) t^2 - 6a t + a = 0 in (0, 1/3): t* = a / (3a + sqrt(6a^2 + 2a))
    long double alpha_ex = 18.0L / log2_ld(8.0L / 7.0L);
    long double disc = 6.0L * alpha_ex * alpha_ex + 2.0L * alpha_ex;
    long double th_ex = alpha_ex / (3.0L * alpha_ex + std::sqrt(disc));
    long double c_ex = th_ex * (1.0L - 3.0L * th_ex) / (3.0L * (1.0L - th_ex) * (th_ex + alpha_ex));
    max_err = std::max(max_err, std::fabsl(th_ex - extract_num_after_key(j, "theta_star_exact")));
    max_err = std::max(max_err, std::fabsl(c_ex - extract_num_after_key(j, "c_star_exact")));

    // Check c_paper (alpha = 96)
    long double alpha_p = 96.0L;
    long double disc_p = 6.0L * alpha_p * alpha_p + 2.0L * alpha_p;
    long double th_p = alpha_p / (3.0L * alpha_p + std::sqrt(disc_p));
    long double c_p = th_p * (1.0L - 3.0L * th_p) / (3.0L * (1.0L - th_p) * (th_p + alpha_p));
    max_err = std::max(max_err, std::fabsl(c_p - extract_num_after_key(j, "c_star_paper")));

    // Check flagged product-branch key rates at k=64, theta=1/6, p=1e-2: K_D(aA'':BB')=p*k, K_D(A'':BB')<=p*U
    std::regex re_p("\"DeltaKD_lb\"\\s*:\\s*\"([0-9.eE+-]+)\"\\s*,\\s*\"KD_App_BBp_ub\"\\s*:\\s*\"([0-9.eE+-]+)\"\\s*,\\s*\"KD_aApp_BBp\"\\s*:\\s*\"([0-9.eE+-]+)\"[^}]*?\"p\"\\s*:\\s*\"1e-2\"");
    std::smatch mp;
    require(std::regex_search(j, mp, re_p), "Found T1 flagged product-branch row p=1e-2");
    const long double p_val = 1e-2L;
    const long double d64 = std::ldexp(1.0L, 64);
    const long double u64 = ((log2_ld(3.0L) + 128.0L + std::log1p(1.0L / d64 + 1.0L / (3.0L * d64 * d64)) / ln2_ld()) / 3.0L +
                             std::log1p(1.0L / d64) / ln2_ld()) / (5.0L / 6.0L);
    const long double kd_full_py = std::stold(mp[3].str());
    const long double kd_ret_py = std::stold(mp[2].str());
    const long double dkd_py = std::stold(mp[1].str());
    max_err = std::max(max_err, std::fabsl(kd_full_py - p_val * 64.0L));
    max_err = std::max(max_err, std::fabsl(kd_ret_py - p_val * u64));
    max_err = std::max(max_err, std::fabsl(dkd_py - p_val * (64.0L - u64)));
    return max_err;
}

// --- Theorem 2: crossover iota_c(mu_*=0.1, d=8) and non-commuting 2x2 D <= D2 check ---
long double check_t2(const std::string& data_dir) {
    const std::string j = read_file(data_dir + "/results_t2.json");
    // Locate crossover for d=8, mu_*=1e-1
    const std::string marker = "\"d\": 8,\n      \"iota_crossover\": \"";
    // Use regex instead of whitespace assumption
    std::regex re("\"d\"\\s*:\\s*8\\s*,\\s*\"iota_crossover\"\\s*:\\s*\"([0-9.eE+-]+)\"\\s*,\\s*\"log10_iota_crossover\"\\s*:\\s*\"([0-9.eE+-]+)\"\\s*,\\s*\"mu_star\"\\s*:\\s*\"1e-1\"");
    std::smatch m;
    require(std::regex_search(j, m, re), "Found T2 crossover d=8, mu=1e-1");
    long double iota_py = std::stold(m[1].str());

    long double lo = -30.0L, hi = -1.0L;
    const long double mu = 0.1L;
    const long double logd = log2_ld(8.0L);
    for (int it = 0; it < 150; ++it) {
        long double mid = 0.5L * (lo + hi);
        long double io = std::pow(10.0L, mid);
        long double di = delta_cmi_ld(io);
        long double f = (4.0L * io / mu) - (2.0L * di * logd + 2.0L * g_ld(di));
        if (f < 0.0L) lo = mid; else hi = mid;
    }
    long double iota_cpp = std::pow(10.0L, 0.5L * (lo + hi));
    long double rel_err = std::fabsl(iota_cpp - iota_py) / iota_py;

    // Also check exact D_2 bound for d=8, mu=0.1, iota=1e-6
    long double io = 1e-6L;
    long double d2_ub = 2.0L * log2_ld(1.0L + 2.0L * (-std::expm1(-ln2_ld() * io)) / mu);
    std::regex re2("\"d\"\\s*:\\s*8\\s*,\\s*\"iota\"\\s*:\\s*\"1e-6\"\\s*,\\s*\"mu_star\"\\s*:\\s*\"1e-1\"[^}]*?\"ub_d2_petz\"\\s*:\\s*\"([0-9.eE+-]+)\"");
    std::smatch m2;
    require(std::regex_search(j, m2, re2), "Found T2 d2_petz d=8, mu=1e-1, iota=1e-6");
    long double py_d2 = std::stold(m2[1].str());
    long double err2 = std::fabsl(d2_ub - py_d2) / py_d2;

    // Also verify rank-deficient Pauli-twisted witness rho^(q)_{aAB} at q=0.5 and q=0.3
    long double err3 = 0.0L;
    for (const char* qstr : {"0.5", "0.3"}) {
        const long double q = std::stold(qstr);
        const std::string qpat = std::string("\"Ic_B_given_aA_bits\"\\s*:\\s*\"([0-9.eE+-]+)\"[^}]*?\"iota_bits\"\\s*:\\s*\"([0-9.eE+-]+)\"[^}]*?\"mu_star\"\\s*:\\s*\"([0-9.eE+-]+)\"[^}]*?\"q\"\\s*:\\s*") + qstr;
        std::regex rew(qpat);
        std::smatch mw;
        require(std::regex_search(j, mw, rew), std::string("Found T2 twisted witness q=") + qstr);
        const long double ic_py = std::stold(mw[1].str());
        const long double io_py = std::stold(mw[2].str());
        const long double mu_py = std::stold(mw[3].str());

        const long double disc_q = std::sqrt(1.0L - 2.0L * q * (1.0L - q));
        const long double lp = 0.25L * (1.0L + disc_q);
        const long double lm = 0.25L * (1.0L - disc_q);
        const long double mu_cpp = (q * lm) / (2.0L * (1.0L - q));
        const long double s_aA = -2.0L * (lp * log2_ld(lp) + lm * log2_ld(lm));
        const long double s_rho = 1.0L;  // U (I_2/2 x |phi_q><phi_q|) U^\dagger has eigenvalues {1/2, 1/2, 0^6}
        const long double s_AB = h2_ld(q) + 1.0L;
        const long double s_A = h2_ld(q);
        const long double ic_cpp = s_aA - s_rho;
        const long double io_cpp = s_aA + s_AB - s_rho - s_A;
        const long double del_fr = std::sqrt(-std::expm1(-ln2_ld() * io_cpp));
        require(6.0L * mu_cpp <= del_fr, "rank-deficit (D-r)*mu_* <= delta_fr");
        err3 = std::max(err3, std::fabsl(mu_cpp - mu_py) / mu_py);
        err3 = std::max(err3, std::fabsl(ic_cpp - ic_py) / std::max(1.0L, std::fabsl(ic_py)));
        err3 = std::max(err3, std::fabsl(io_cpp - io_py) / io_py);
    }
    return std::max(std::max(rel_err, err2), err3);
}

// --- Theorem 3: exact D2 root q_max and crossover eps*(M) ---
long double solve_q_max_ld(long double M, long double eps) {
    long double y = (1.0L - eps) / M;
    long double rhs = h2_ld(eps) + eps * log2_ld(M - 1.0L);
    if (-log2_ld(y) <= rhs) return 1.0L;
    long double log_lo = log2_ld(y), log_hi = 0.0L;
    for (int it = 0; it < 160; ++it) {
        long double log_mid = 0.5L * (log_lo + log_hi);
        long double mid = std::pow(2.0L, log_mid);
        if (D2_ld(mid, y) - rhs < 0.0L) log_lo = log_mid; else log_hi = log_mid;
    }
    return std::pow(2.0L, 0.5L * (log_lo + log_hi));
}

long double check_t3(const std::string& data_dir) {
    const std::string j = read_file(data_dir + "/results_t3.json");
    // Check witness M=1024, eps=1e-6
    std::regex re("\"M\"\\s*:\\s*1024\\s*,\\s*\"eps\"\\s*:\\s*\"1e-6\"\\s*,[\\s\\S]*?\"q_max_ours\"\\s*:\\s*\"([0-9.eE+-]+)\"");
    std::smatch m;
    require(std::regex_search(j, m, re), "Found T3 witness M=1024");
    long double q_py = std::stold(m[1].str());
    long double q_cpp = solve_q_max_ld(1024.0L, 1e-6L);
    long double err1 = std::fabsl(q_cpp - q_py) / q_py;

    // Check crossover log2M=20 (JSON keys sorted alphabetically!)
    std::regex re2("\"eps_star\"\\s*:\\s*\"([0-9.eE+-]+)\"\\s*,\\s*\"eps_star_times_sqrtM\"\\s*:\\s*\"([0-9.eE+-]+)\"\\s*,\\s*\"log2M\"\\s*:\\s*20\\s*,\\s*\"log2_eps_star_over_log2M\"");
    std::smatch m2;
    require(std::regex_search(j, m2, re2), "Found T3 crossover log2M=20");
    long double ep_py = std::stold(m2[1].str());
    long double M = std::ldexp(1.0L, 20);
    long double lo = 0.0L, hi = 1.0L / std::sqrt(M);
    for (int it = 0; it < 160; ++it) {
        long double mid = 0.5L * (lo + hi);
        long double y = (1.0L - mid) / M;
        long double rhs = h2_ld(mid) + mid * log2_ld(M - 1.0L);
        if (rhs - D2_ld(std::sqrt(y), y) < 0.0L) lo = mid; else hi = mid;
    }
    long double ep_cpp = 0.5L * (lo + hi);
    long double err2 = std::fabsl(ep_cpp - ep_py) / ep_py;
    return std::max(err1, err2);
}

// --- Theorem 4: E_sq Winter+Uhlmann bound & LYQ entropy margin ---
long double check_t4(const std::string& data_dir) {
    const std::string j = read_file(data_dir + "/results_t4.json");
    std::regex re("\"d\"\\s*:\\s*8\\s*,\\s*\"delta\"\\s*:\\s*\"[0-9.eE+-]+\"\\s*,[^}]*?\"iota\"\\s*:\\s*\"1e-6\"\\s*,[^}]*?\"ub_esq_winter_uhlmann\"\\s*:\\s*\"([0-9.eE+-]+)\"");
    std::smatch m;
    require(std::regex_search(j, m, re), "Found T4 E_sq d=8, iota=1e-6");
    long double esq_py = std::stold(m[1].str());
    long double di = delta_cmi_ld(1e-6L);
    long double v = std::sqrt(2.0L * di - di * di);
    long double esq_cpp = 2.0L * v * log2_ld(8.0L) + g_ld(v);
    long double err1 = std::fabsl(esq_cpp - esq_py) / esq_py;

    // LYQ k=64 margin: S_Omega = 1 + 4*64 + 6*(192*64)
    long double k = 64.0L;
    long double d = std::ldexp(1.0L, 64);
    long double m_blk = 192.0L * k;
    long double S_om = 1.0L + 4.0L * k + 6.0L * m_blk;
    long double u_val = ((log2_ld(3.0L) + 2.0L * k + std::log1p(1.0L / d + 1.0L / (3.0L * d * d)) / ln2_ld()) / 3.0L +
                         std::log1p(1.0L / d) / ln2_ld()) / (5.0L / 6.0L);
    long double dkd_lb = k - u_val;
    long double h2_err = h2_ld(1.0L / (2.0L * d));
    long double margin = S_om - (dkd_lb + h2_err);
    std::regex re2("\"k\"\\s*:\\s*64\\s*,[\\s\\S]*?\"margin_bits\"\\s*:\\s*\"([0-9.eE+-]+)\"");
    std::smatch m2;
    require(std::regex_search(j, m2, re2), "Found T4 LYQ k=64 margin");
    long double margin_py = std::stold(m2[1].str());
    long double err2 = std::fabsl(margin - margin_py) / margin_py;
    return std::max(err1, err2);
}

// --- Theorem 5: Schmitt-Sutter kappa_{delta,d} and Hadamard tau_0 k0 ---
long double check_t5(const std::string& data_dir) {
    const std::string j = read_file(data_dir + "/results_t5.json");
    std::regex re("\"b51_over_kappa\"[\\s\\S]*?\"d\"\\s*:\\s*8\\s*,\\s*\"delta\"\\s*:\\s*\"1e-4\"\\s*,\\s*\"kappa_eq9\"\\s*:\\s*\"([0-9.eE+-]+)\"");
    std::smatch m;
    require(std::regex_search(j, m, re), "Found T5 kappa(1e-4, 8)");
    long double kap_py = std::stold(m[1].str());
    long double kap_cpp = kappa_ss_ld(1e-4L, 8);
    long double err1 = std::fabsl(kap_cpp - kap_py) / kap_py;

    long double q0 = 2.0L - std::sqrt(2.0L);
    long double k0_cpp = 1.0L - h2_ld(q0);
    long double k0_py = extract_num_after_key(j, "k0_DW_lb_bits");
    long double err2 = std::fabsl(k0_cpp - k0_py);
    return std::max(err1, err2);
}

}  // namespace

int main(int argc, char** argv) {
    const std::string data_dir = (argc >= 2) ? std::string(argv[1]) : "data";
    const long double e1 = check_t1(data_dir);
    const long double e2 = check_t2(data_dir);
    const long double e3 = check_t3(data_dir);
    const long double e4 = check_t4(data_dir);
    const long double e5 = check_t5(data_dir);

    require(e1 < kTol && e2 < kTol && e3 < kTol && e4 < kTol && e5 < kTol, "tolerance exceeded");
    std::cout << std::scientific << std::setprecision(2)
              << "CPP17 CROSSCHECK PASS: T1=" << static_cast<double>(e1)
              << " T2=" << static_cast<double>(e2)
              << " T3=" << static_cast<double>(e3)
              << " T4=" << static_cast<double>(e4)
              << " T5=" << static_cast<double>(e5) << "\n";
    return 0;
}

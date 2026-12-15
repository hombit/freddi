#ifndef FREDDI_FREDDI_STATE_HPP
#define FREDDI_FREDDI_STATE_HPP

#include <functional>  // bind, function
#include <vector>

#include <boost/optional.hpp>

#include <arguments.hpp>
#include <passband.hpp>
#include <rochelobe.hpp>
#include <spectrum.hpp>
#include <star.hpp>
#include <util.hpp>


class FreddiState {
protected:
	typedef std::function<vecd (const vecd&, const vecd&, size_t, size_t)> wunc_t;
public:
	enum DiskIntegrationRegion {
		HotRegion,
		ColdRegion,
	};
private:
	class BasicWind {
	protected:
		vecd A_, B_, C_, Vwind_;
    	double R_IC_;
		double T_ic_ = 0.0; // inverse Compton temperature, K; 0 for wind types without one (see BasicWind::BasicWind)
	public:
		explicit BasicWind(const FreddiState&);
		virtual ~BasicWind() = 0;
		virtual BasicWind* clone() const = 0;
		virtual void update(const FreddiState&) {}
		inline const vecd& A() const { return A_; }
		inline const vecd& B() const { return B_; }
		inline const vecd& C() const { return C_; }
		inline double R_IC() const { return R_IC_; }
		inline double T_ic() const { return T_ic_; }
	};

	class NoWind: public BasicWind {
	public:
		explicit NoWind(const FreddiState& state): BasicWind(state) {}
		~NoWind() override = default;
		NoWind(const NoWind&) = default;
		virtual NoWind* clone() const override { return new NoWind(*this); }
	};

	class SS73CWind: public BasicWind {
	public:
		explicit SS73CWind(const FreddiState& state);
		~SS73CWind() override = default;
		SS73CWind(const SS73CWind&) = default;
		virtual SS73CWind* clone() const override { return new SS73CWind(*this); }
	};

	class Cambier2013Wind: public BasicWind {
	private:
		// windparams
		const double kC;
		const double R_IC2out;
	public:
		explicit Cambier2013Wind(const FreddiState& state);
		~Cambier2013Wind() override = default;
		Cambier2013Wind(const Cambier2013Wind&) = default;
		virtual Cambier2013Wind* clone() const override { return new Cambier2013Wind(*this); }
	};

	class testAWind: public BasicWind {
	private:
		// windparams
		const double kA;
	public:
		explicit testAWind(const FreddiState& state);
		~testAWind() override = default;
		testAWind(const testAWind&) = default;
		virtual testAWind* clone() const override { return new testAWind(*this); }
	};

	class testBWind: public BasicWind {
	private:
		// windparams
		const double kB;
	public:
		explicit testBWind(const FreddiState& state);
		~testBWind() override = default;
		testBWind(const testBWind&) = default;
		virtual testBWind* clone() const override { return new testBWind(*this); }
	};

	class testCWind: public BasicWind {
	private:
		// windparams
		const double kC;
	public:
		explicit testCWind(const FreddiState& state);
		~testCWind() override = default;
		testCWind(const testCWind&) = default;
		virtual testCWind* clone() const override { return new testCWind(*this); }
	};

	class testCq0Shields1986Wind: public BasicWind {
	private:
		// windparams
		const double C_w;
		const double R_w;
	public:
		explicit testCq0Shields1986Wind(const FreddiState& state);
		~testCq0Shields1986Wind() override = default;
		testCq0Shields1986Wind(const testCq0Shields1986Wind&) = default;
		virtual testCq0Shields1986Wind* clone() const override { return new testCq0Shields1986Wind(*this); }
		virtual void update(const FreddiState&) override;
	};
	
	class Janiuk2015Wind: public BasicWind {
	//Janiuk A., Grzedzielski M., Capitanio F., Bianchi S., 2015, Interplay between heartbeat oscillations and wind outflow in microquasar IGR J17091-3624 A&A, 574, A92
	//doi:10.1051/0004-6361/201425003
	private:
		// windparams
		const double A_0;
		const double B_1;
	public:
		explicit Janiuk2015Wind(const FreddiState& state);
		~Janiuk2015Wind() override = default;
		Janiuk2015Wind(const  Janiuk2015Wind&) = default;
		virtual Janiuk2015Wind* clone() const override { return new Janiuk2015Wind(*this); }
		virtual void update(const FreddiState&) override;
	};
	
	class Shields1986Wind: public BasicWind {
	//G. A. Shields, C. F. McKee, D. N. C. Lin, and M. C. Begelman. Compton-heated winds andcoronae above accretion disks. II - Instability and oscillations. ApJ, 306:90–106, July 1986.
	//doi:10.1086/164322
	private:
		// windparams
		const double Xi_max;
		const double T_ic_const;
		double T_ic;
		const double Pow;
	public:
		explicit Shields1986Wind(const FreddiState& state);
		~Shields1986Wind() override = default;
		Shields1986Wind(const Shields1986Wind&) = default;
		virtual Shields1986Wind* clone() const override { return new Shields1986Wind(*this); }
		virtual void update(const FreddiState&) override;
	};

	class Woods1996AGNWind: public BasicWind {
	//D. T. Woods, R. I. Klein, J. I. Castor, C. F. McKee, and J. B. Bell. X-Ray–heated Coronae andWinds from Accretion Disks: Time-dependent Two-dimensional Hydrodynamics with AdaptiveMesh Refinement. ApJ, 461:767, April 1996
	//doi:10.1086/177101
	private:
		// windparams
		const double C_0;
		const double T_ic_const;
		double T_ic;
	public:
		explicit Woods1996AGNWind(const FreddiState& state);
		~Woods1996AGNWind() override = default;
		Woods1996AGNWind(const Woods1996AGNWind&) = default;
		virtual Woods1996AGNWind* clone() const override { return new Woods1996AGNWind(*this); }
		virtual void update(const FreddiState&) override;
	};
	public: // to make it accesible in ns_evolution
		class Woods1996ShieldsApproxWind : public BasicWind {
		//D. T. Woods, R. I. Klein, J. I. Castor, C. F. McKee, and J. B. Bell. X-Ray–heated Coronae andWinds from Accretion Disks: Time-dependent Two-dimensional Hydrodynamics with AdaptiveMesh Refinement. ApJ, 461:767, April 1996
		//doi:10.1086/177101
		protected:
			// windparams , changed from private to protectes to make them accesible in ns_evolution
			const double Xi_max;
			const double T_ic_const;
			double T_ic;
			const double Pow;
			const double IrAngDis;
		public:
			explicit Woods1996ShieldsApproxWind(const FreddiState& state);
			~Woods1996ShieldsApproxWind() override = default;
			Woods1996ShieldsApproxWind(const Woods1996ShieldsApproxWind&) = default;
			virtual Woods1996ShieldsApproxWind* clone() const override { return new Woods1996ShieldsApproxWind(*this); }
			virtual void update(const FreddiState&) override;
		};
	
	class PeriodPaperWind : public BasicWind {
	// Avakyan, 2021
	// https://ui.adsabs.harvard.edu/abs/2021arXiv210511974A/
	private:
		// windparams
		const double C_w;
	public:
		explicit PeriodPaperWind(const FreddiState& state);
		~PeriodPaperWind() override = default;
		PeriodPaperWind(const PeriodPaperWind&) = default;
		virtual PeriodPaperWind* clone() const override { return new PeriodPaperWind(*this); }
		virtual void update(const FreddiState&) override;
	};
	
protected:
	class BasicFreddiIrradiationSource {
	public:
		virtual ~BasicFreddiIrradiationSource() = 0;
		virtual double angular_dist(double mu) const = 0; // mu = cos(angle between ray and normal)
		virtual std::unique_ptr<IrrSource> irr_source(FreddiState& state, double luminosity) const = 0;
	protected:
		Vec3 position(const FreddiState& state) const;
		double Height2R(FreddiState& state) const;
	};

	class IsotropicFreddiIrradiationSource: public BasicFreddiIrradiationSource {
	public:
		~IsotropicFreddiIrradiationSource() override = default;
		double angular_dist(double mu) const override;
		std::unique_ptr<IrrSource> irr_source(FreddiState& state, double luminosity) const override;
	};

	class PlaneFreddiIrradiationSource: public BasicFreddiIrradiationSource {
	protected:
		const UnitVec3 normal;
	public:
		PlaneFreddiIrradiationSource();
		~PlaneFreddiIrradiationSource() override = default;
		double angular_dist(double mu) const override;
		std::unique_ptr<IrrSource> irr_source(FreddiState& state, double luminosity) const override;
	};

private:
	class DiskStructure {
	public:
		FreddiArguments args;
		size_t Nt;
		size_t Nx;
		double GM;
		double R_g;
		double eta;
		double semiaxis;
		double inclination;
		double cosi;
		double distance;
		double cosiOverD2;
		OpacityRelated oprel;
		vecd h;
		vecd R;
		vecd v_esc;
		wunc_t wunc;
	private:
		static vecd initialize_h(const FreddiArguments& args, size_t Nx);
		static vecd initialize_R(const vecd& h, double GM);
		static vecd initialize_v_esc(const vecd& R, double GM);
	public:
		DiskStructure(const FreddiArguments& args, const wunc_t& wunc);
	};

	class CurrentState {
	public:
		double Mdot_out;
		double Mdot_in_prev = -INFINITY;
		double Mdot_outer_boundary;
		int bc_clamped = 0; // diagnostic: Picard iterations in which the outer boundary condition was clamped (max over the step's solves)
		double bc_factor = 1.0; // diagnostic: effective / requested outer boundary condition (min over the step's solves)
		double Mdot_out_bc = 0.0; // diagnostic: dF/dh at the outer edge after the step's last disc-equation solve, before truncateOuterRadius moves the edge
		double t;
		size_t i_t;
		size_t first;
		size_t last;
		vecd F;
		double F_in;
		double R_dotM0_before_shift = 0.0;
		double maxR_Qirr_no_role = 0.0;
		//double DIM_front_Mdot_factor = 0.0;
		explicit CurrentState(const DiskStructure& str);
		CurrentState(const CurrentState&) = default;
		CurrentState& operator=(const CurrentState&) = default;
	private:
		static size_t initializeFirst(const DiskStructure& str);
		static vecd initializeF(const DiskStructure& str);
	};

	struct DiskOptionalStructure {
		boost::optional<double> Mdisk;
		boost::optional<double> Lx;
		boost::optional<double> Mdot_wind;
		boost::optional<double> Mdot_wind_cold;
		//boost::optional<double> Mdot_wind_running;
		boost::optional<vecd> W, Tph, Qx, Tph_vis, Tph_X, Tirr, Kirr, Sigma, Height, Shadow,Column_density_wind,Mdot_wind_running,tau_perp_wind,tau_perp_corona,tau_r_wind,tau_r_corona;
	};

protected:
	std::shared_ptr<const DiskStructure> str_;
	CurrentState current_;
	mutable DiskOptionalStructure opt_str_;
	std::unique_ptr<BasicWind> wind_;
	std::shared_ptr<BasicFreddiIrradiationSource> disk_irr_source_;
	RocheLobe star_roche_lobe_;
	mutable IrradiatedStar star_;
public:
	FreddiState(const FreddiArguments& args, const wunc_t& wunc);
	explicit FreddiState(const FreddiState&);
	FreddiState(FreddiState&&) = delete;
	FreddiState& operator=(const FreddiState&) = delete;
	FreddiState& operator=(FreddiState&&) = delete;
	virtual void step(double tau);
private:
	void initializeWind();
// str_
public:
	inline size_t Nt() const { return str_->Nt; }
	inline size_t Nx() const { return str_->Nx; }
	inline double GM() const { return str_->GM; }
	inline double R_g() const { return str_->R_g; }
	inline double eta() const { return str_->eta; }
	inline double semiaxis() const { return str_->semiaxis; }
	inline double inclination() const { return str_->inclination; }
	inline double cosi() const { return str_->cosi; }
	inline double distance() const { return str_->distance; }
	inline double cosiOverD2() const { return str_->cosiOverD2; }
	inline const OpacityRelated& oprel() const { return str_->oprel; }
	inline const wunc_t& wunc() const { return str_->wunc; }
	inline const FreddiArguments& args() const { return str_->args; }
	inline const vecd& h() const { return str_->h; }
	inline const vecd& R() const { return str_->R; }
	inline const vecd& v_esc() const { return str_->v_esc; }
	inline const vecd& lambdas() const { return str_->args.flux->lambdas; }
	inline Star& star() { return star_; }
	void replaceArgs(const FreddiArguments& args);  // Danger!
// current_
public:
	inline double Mdot_out() const { return current_.Mdot_out; }
	inline double Mdot_outer_boundary() const { return current_.Mdot_outer_boundary; }
	inline int bc_clamped() const { return current_.bc_clamped; }
	inline double bc_factor() const { return current_.bc_factor; }
	inline double Mdot_out_bc() const { return current_.Mdot_out_bc; }
	inline double F_in() const { return current_.F_in; }
	inline const vecd& F() const { return current_.F; }
	inline double t() const { return current_.t; }
	inline size_t i_t() const { return current_.i_t; };
	inline size_t first() const { return current_.first; }
	inline size_t last() const { return current_.last; }
	inline double Mdot_in_prev() const { return current_.Mdot_in_prev; }
	inline double R_dotM0_before_shift()  const { return current_.R_dotM0_before_shift; }
	inline double maxR_Qirr_no_role()  const  { return current_.maxR_Qirr_no_role; }
	//inline double DIM_front_Mdot_factor()  const  { return current_.DIM_front_Mdot_factor; }
protected:
	inline void set_Mdot_in_prev(double Mdot_in) { current_.Mdot_in_prev = Mdot_in; }
	inline void set_Mdot_in_prev() { set_Mdot_in_prev(Mdot_in()); }
	inline void set_Mdot_outer_boundary(double Mdot_boundary) { current_.Mdot_outer_boundary = Mdot_boundary; }
	inline void set_R_dotM0_before_shift(double r) { current_.R_dotM0_before_shift = r; }
	inline void set_maxR_Qirr_no_role(double r) {current_.maxR_Qirr_no_role = r;}
	//inline void set_DIM_front_Mdot_factor(double r) { current_.DIM_front_Mdot_factor = r; }
	virtual IrradiatedStar::sources_t star_irr_sources();
public:
	inline double omega_R(double r) const { return std::sqrt(GM() / (r*r*r)); }
	inline double omega_i(size_t i) const { return omega_R(R()[i]); }
	virtual double Mdot_in() const;
    virtual double Mdot_out_from_F() const;
    virtual double Lbol_disk() const;
	virtual double L_edd_disk() const;
	virtual double T_ic_current(double T_ic_const) const;
	virtual double R_iC_from_T_ic(double T_ic) const;
    virtual double Rfront_Rhot(double r, double z_r) const;
	virtual double obtain_Mdot_outer_boundary() const;
	virtual double Tirr_critical(double r, int ii) const ;
	virtual void find_R_max_where_Qirr_works () ;
	virtual void verify_disc_mass(double tau);
	double phase_opt() const;
// wind_
public:
	virtual vecd windA() const { return wind_->A(); }
	virtual vecd windB() const { return wind_->B(); }
	virtual vecd windC() const { return wind_->C(); }
	virtual vecd v_wind() const { return str_->v_esc; }
// disk_irr_source_
protected:
	static std::shared_ptr<BasicFreddiIrradiationSource> initializeFreddiIrradiationSource(const std::string& angular_dist_type);
    vecd local_escape_velocity() const;
public:
	inline double angular_dist_disk(const double mu) const { return disk_irr_source_->angular_dist(mu); }
// opt_str_
protected:
	virtual void invalidate_optional_structure();

	template <DiskIntegrationRegion Region> size_t region_first() const {
		if constexpr(Region == HotRegion) {
			return first();
		} else if constexpr(Region == ColdRegion) {
			return last() + 1;
		} else {
			static_assert("Wrong Region template argument");
		}
	}
	template <DiskIntegrationRegion Region> size_t region_last() const {
		if constexpr(Region == HotRegion) {
			return last();
		} else if constexpr(Region == ColdRegion) {
			return Nx() - 1;
		} else {
			static_assert("Wrong Region template argument");
		}
	}
	template <DiskIntegrationRegion Region> double integrate(const vecd& values) const {
		return disk_radial_trapz(R(), values, region_first<Region>(), region_last<Region>());
	}
	template <DiskIntegrationRegion Region> double integrate(const std::function<double (size_t)>& func) const {
		return disk_radial_trapz(R(), func, region_first<Region>(), region_last<Region>());
	}
	template <DiskIntegrationRegion Region> double integrate(const vecd& x, const std::function<double (size_t)>& func) const {
		return trapz(x, func, region_first<Region>(), region_last<Region>());
	}
	template <DiskIntegrationRegion Region> double lazy_integrate(boost::optional<double>& x, const vecd& values) const {
		if (!x) {
			x = integrate<Region>(values);
		}
		return *x;
	}
	template<DiskIntegrationRegion Region> double lazy_integrate(boost::optional<double> &opt, const vecd& x, const std::function<double (size_t)>& values) const {
		if (!opt) {
			opt = integrate<Region>(x, values);
		}
		return *opt;
	}
	template <DiskIntegrationRegion Region> double I_lambda(double lambda) const {
		const vecd* T;
		if constexpr(Region == HotRegion) {
			T = &Tph();
		} else if constexpr(Region == ColdRegion) {
			T = &Tirr();
		} else {
			static_assert("Wrong Region template argument");
		}
		return integrate<Region>([T, lambda](const size_t i) -> double { return Spectrum::Planck_lambda((*T)[i], lambda); });
	}
	double lazy_magnitude(boost::optional<double>& m, double lambda, double F0) const;
	virtual const vecd& Qx() const;
public:
	double Lx() const;
	double Fx() const;
	const vecd& W() const;
	const vecd& Sigma() const;
	const vecd& Tph() const;
	const vecd& Tph_vis() const;
	const vecd& Tph_X() const;
	const vecd& Tirr() const;
	const vecd& Kirr() const;
	double Cirr_scatter_dependent(size_t i) const;
	double Cirr_Dubus2019() const;
	double Cirr_direct_analytic(size_t i) const;
	const vecd& Height() const;
	const vecd& Shadow() const;
	const vecd& Mdot_wind_running() const;
	const vecd& Column_density_wind() const;
	const vecd& tau_perp_wind() const;
	const vecd& tau_perp_corona() const;
	const vecd& tau_r_wind() const;
	const vecd& tau_r_corona() const;
	double R_hc() const;
	double R_IC_corona() const;
	double z_disk_corona(size_t i) const;
	double tau_r_corona_at_R_IC() const;
	size_t i_Fmax() const;
	double tau_parallel_corona(size_t i) const;
	double tau_parallel_wind(size_t i) const;
	double Luminosity(const vecd& T, double nu1, double nu2) const;
	inline double magnitude(const double lambda, const double F0) const {
		return -2.5 * std::log10(I_lambda<HotRegion>(lambda) * cosiOverD2() / F0);
	}
	template <DiskIntegrationRegion Region> double flux_region(double lambda) const {
		return I_lambda<Region>(lambda) * m::pow<2>(lambda) / GSL_CONST_CGSM_SPEED_OF_LIGHT * cosiOverD2();
	}
	template <DiskIntegrationRegion Region> double flux_region(const Passband& passband) const {
		const double intens = trapz(
				passband.lambdas,
				[this, &passband](const size_t i) -> double {
					return I_lambda<Region>(passband.lambdas[i]) * passband.transmissions[i];
				},
				0,
				passband.data.size() - 1);
		return intens * cosiOverD2() / passband.t_dnu;
	}
	inline double flux(const double lambda) const { return flux_region<HotRegion>(lambda); }
	inline double flux(const Passband& passband) const  { return flux_region<HotRegion>(passband); }
	double flux_star(double lambda, double phase) const;
	double flux_star(const Passband& passband, double phase) const;
	inline double flux_star(double lambda) const { return flux_star(lambda, phase_opt()); }
	inline double flux_star(const Passband& passband) const { return flux_star(passband, phase_opt()); }
	inline double Mdisk() const { return lazy_integrate<HotRegion>(opt_str_.Mdisk, Sigma()); }
protected:
	double dMdot_wind_dh(size_t i) const;
public:
	double Mdot_wind() const;
	double Mdot_wind_cold() const;
	double Mdot_wind_Dubus2019() const;
	double R_wind_inner_launch_radius(double R_iC) const;
	double Mdot_wind_running(const int ii) const;
	double Column_density_wind(const int ii) const;
	double Sigma_minus(double r) const;
	double Sigma_plus(double r) const;
	double Teff_plus(double r) const;
	double R_cooling_front(double r, double sigma_at_r) const;
	double R_vis_struct (double r, double z2r_at_r) const;
	double v_cooling_front(double r, double sigma_at_r) const;
	double v_visc(double r, double z2r) const;
	int Tirr_exceed_critical(const int i) const; // check Tirr > Tcrit (1) or not (0)
};

#endif //FREDDI_FREDDI_STATE_HPP

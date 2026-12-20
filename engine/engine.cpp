#include <iostream>
#include <vector>

/* sol = a + const * b */
void add_scaled(const std::vector<double>& a,
    const std::vector<double>& b,
    const double & scalar,
    std::vector<double>& sol) {
    
    for(int i = 0; i < a.size(); i++) {
        sol[i] = a[i] + scalar*b[i];
    }
    
}

class DynamicSystem {
protected:
    std::vector<double> x_;
    std::vector<double> u_;
    std::vector<double> y_;
    double t_ = 0.0;

    std::vector<double> k1_, k2_, k3_, k4_, temp_;

    virtual void derivatives(double t, 
        const std::vector<double>& x, 
        const std::vector<double>& u, 
        const std::vector<double>& y, 
        std::vector<double>& dxdt) const = 0;

public:
    DynamicSystem(int n_states, int n_inputs, int n_outputs)
    : x_(n_states, 0.0), u_(n_inputs, 0.0), y_(n_outputs, 0.0),
    k1_(n_states, 0.0), k2_(n_states, 0.0), k3_(n_states),
    k4_(n_states, 0.0), temp_(n_states, 0.0) {}

    virtual ~DynamicSystem() = default;

    void set_states(const std::vector<double>& s) {
        x_ = s;
    }

    /* Need to add rk4 integrator and a way to pass the dynamics */
    void step(double dt) {
        derivatives(t_, x_, u_, y_, k1_);

        add_scaled(x_, k1_, 0.5*dt, temp_);
        derivatives(t_ + 0.5*dt, temp_, u_, y_, k2_);

        add_scaled(x_, k2_, 0.5*dt, temp_);
        derivatives(t_ + 0.5*dt, temp_, u_, y_, k3_);

        add_scaled(x_, k3_, 0.5*dt, temp_);
        derivatives(t_ + 0.5*dt, temp_, u_, y_, k4_);
    }
};

typedef struct vec3_t {
    double x;
    double y;
    double z;
} vec3_t;

typedef struct rocket_state_t {
    vec3_t pos = {0.0, 0.0, 0.0};
    vec3_t vel = {0.0, 0.0, 0.0};
} rocket_state_t;

typedef struct rocket_params_t {
    double mass = 1.0;
} rocket_params_t;  

class Rocket : public DynamicSystem {
private:
    rocket_params_t params_;

protected:
    void derivatives(double t, 
        const std::vector<double>& x, 
        const std::vector<double>& u, 
        const std::vector<double>& y, 
        std::vector<double>& dxdt) const override  {
        /* (m*x')' = sum(F)
         * x'' = g 
         * x[0] = x
         * x[1] = x'
         */
        dxdt[0] = x[3];
        dxdt[1] = x[4];
        dxdt[2] = x[5];
        dxdt[3] = 9.81; // Magic number just for testing.    
        dxdt[4] = 0.0;
        dxdt[5] = 0.0;
    }

public:
    Rocket(const rocket_params_t& params) 
    : DynamicSystem(6, 1, 0), params_(params) {} // Some fun magic numbers

    void set_state(const rocket_state_t& s) {
        DynamicSystem::set_states({
            s.pos.x, 
            s.pos.y, 
            s.pos.z, 
            s.vel.x, 
            s.vel.y, 
            s.vel.z});
    }
};

int main() {
    Rocket ody({.mass = 48});
    ody.set_state({.pos = {1.0, 50.0, 4.3}, .vel = {0.0, 0.0, 0.0}});

    ody.step(0.5);

    std::cout << "I think it is working??" << std::endl;
    return 0;
}

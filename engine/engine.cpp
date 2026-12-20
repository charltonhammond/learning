#include <iostream>
#include <vector>

using vecn_t = std::vector<double>;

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
    double dry_mass = 1.0;
} rocket_params_t;  


/* sol = a + const * b */
void add_scaled(const vecn_t& a,
    const vecn_t& b,
    const double & scalar,
    vecn_t& sol) {
    
    for(int i = 0; i < a.size(); i++) {
        sol[i] = a[i] + scalar*b[i];
    }
    
}

class DynamicSystem {
protected:
    vecn_t x_;
    vecn_t u_;
    vecn_t y_;
    double t_ = 0.0;

    vecn_t k1_, k2_, k3_, k4_, temp_;

    virtual void derivatives(double t, 
        const vecn_t& x, 
        const vecn_t& u, 
        const vecn_t& y, 
        vecn_t& dxdt) const = 0;

public:
    DynamicSystem(int n_states, int n_inputs, int n_outputs)
    : x_(n_states, 0.0), u_(n_inputs, 0.0), y_(n_outputs, 0.0),
    k1_(n_states, 0.0), k2_(n_states, 0.0), k3_(n_states),
    k4_(n_states, 0.0), temp_(n_states, 0.0) {}

    virtual ~DynamicSystem() = default;

    void set_states(const vecn_t& s) {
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

        /* Update to the next state. */
        for(int i = 0; i < x_.size(); i++) {
            x_[i] = x_[i] + (dt/6.0) * (k1_[i] + 2.0*k2_[i] + 2.0*k3_[i] + k4_[i]);
        }
    }

    void print_current_state() {
        std::cout << "---" << std::endl;
        for(int i = 0; i < x_.size(); i++) {
            std::cout << "x[" << i << "]  :  " << x_[i] << std::endl;
        }
    }
};

class Rocket : public DynamicSystem {
private:
    rocket_params_t params_;

protected:
    void derivatives(double t, 
        const vecn_t& x, 
        const vecn_t& u, 
        const vecn_t& y, 
        vecn_t& dxdt) const override  {
        /* Unpacking. */
        vec3_t pos = {x[0], x[1], x[2]};
        vec3_t vel = {x[3], x[4], x[5]};
        
        dxdt[0] = vel.x;
        dxdt[1] = vel.y;
        dxdt[2] = vel.z;
        dxdt[3] = -9.81 + 1.5 * vel.x;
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
    Rocket ody({.dry_mass = 48});
    ody.set_state({.pos = {1.0, 50.0, 4.3}, .vel = {0.0, 0.0, 0.0}});

    for(double t = 0; t < 100; t=t+0.5) {
        ody.step(0.5);
        ody.print_current_state();
    }

    std::cout << "I think it is working??" << std::endl;
    return 0;
}

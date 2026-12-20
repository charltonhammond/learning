#include <iostream>
#include <vector>

class DynamicSystem {
protected:
    std::vector<double> x_;
    std::vector<double> u_;
    std::vector<double> y_;
    double t_ = 0.0;

public:
    DynamicSystem(int n_states, int n_inputs, int n_outputs)
    : x_(n_states, 0.0), u_(n_inputs, 0.0), y_(n_outputs, 0.0) {}

    virtual ~DynamicSystem() = default;

    void set_states(const std::vector<double>& s) {
        x_ = s;
    }

    /* Need to add rk4 integrator and a way to pass the dynamics */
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


    std::cout << "I think it is working??" << std::endl;
    return 0;
}

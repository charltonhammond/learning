#include <iostream>
#include <vector>
#include <cmath>
#include "imgui.h"
#include "implot.h"              
#include "imgui_impl_glfw.h"
#include "imgui_impl_opengl3.h"
#include <GLFW/glfw3.h>

/* Rocket Params, need to make these not hard coded */
#define ROCKET_CD         0.4
#define ROCKET_DRY_MASS   42
#define ROCKET_A          0.008
#define THRUST            5000*0.75

/* Temporary, need to actually do properly. */
const double I_B[3][3] = {
    {1.0, 0.0, 0.0},
    {0.0, 1.0, 0.0},
    {0.0, 0.0, 1.0}
};
const double I_B_INV[3][3] = {
    {1.0, 0.0, 0.0},
    {0.0, 1.0, 0.0},
    {0.0, 0.0, 1.0}
};

/* Environental parameters */
#define ISA_T0_TROPO      288.15    /* K */
#define ISA_L_TROPO       0.0065    /* K/m */
#define ISA_P0_ATM        101325    /* Pa */
#define STANDARD_G        9.80665   /* m/s^2 */   
#define R_DRY_AIR         287.058   /* kg*K */

using vecn_t = std::vector<double>;

typedef struct vec3_t {
    double x;
    double y;
    double z;
} vec3_t;

typedef struct quat_t {
    double w;
    double x;
    double y;
    double z;
} quat_t;

typedef struct mat3x3_t {
    double entry[3][3] {
        {0.0, 0.0, 0.0},
        {0.0, 0.0, 0.0},
        {0.0, 0.0, 0.0}
    };
} mat3x3_t;

typedef struct rocket_state_t {
    vec3_t pos   = {0.0, 0.0, 0.0};
    vec3_t vel   = {0.0, 0.0, 0.0};
    quat_t q     = {1.0, 0.0, 0.0, 0.0}; /* Rocket to inertial */
    vec3_t omega = {0.0, 0.0, 0.0};  
} rocket_state_t;

typedef struct rocket_params_t {
    double length   = 1.0;
    double dry_mass = 1.0;
    double COP      = 1.0;
    double dry_COM  = 1.2;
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

double vec3_dot(const vec3_t& a, const vec3_t& b) {
    return a.x*b.x + a.y*b.y + a.z*b.z;
}

vec3_t vec3_cross(const vec3_t& a, const vec3_t&b) {
    return {
        a.y*b.z - a.z*b.y,
        a.z*b.x - a.x*b.z,
        a.x*b.y - a.y*b.x
    };
}

vec3_t vec3_add(const vec3_t& a, const vec3_t& b) {
    return {
        a.x + b.x,
        a.y + b.y,
        a.z + b.z
    };
}

vec3_t eval3(const mat3x3_t& A, const vec3_t& X) {
    return {
        vec3_dot({A.entry[0][1], A.entry[0][1], A.entry[0][2]}, X),
        vec3_dot({A.entry[1][1], A.entry[1][1], A.entry[1][2]}, X),
        vec3_dot({A.entry[2][1], A.entry[2][1], A.entry[2][2]}, X)
    };
}

void normalise_quat(quat_t& q) {
    double m = std::sqrt(q.w*q.w + q.x*q.x + q.y*q.y + q.z*q.z);
    if(m <= 1e-12) {
        std::cout << "Quaternion magnitude collapsed to zero when trying to normalise." << std::endl;
        std::abort();
    }

    q.w = q.w / m;
    q.x = q.x / m;
    q.y = q.y / m;
    q.z = q.z / m;    
}

quat_t hamilton_product(const quat_t& p, const quat_t& q) {
    return {
        p.w*q.w - p.x*q.x - p.y*q.y - p.z*q.z,
        p.w*q.x + p.x*q.w + p.y*q.z - p.z*q.y,
        p.w*q.y - p.x*q.z + p.y*q.w + p.z*q.x,
        p.w*q.z + p.x*q.y - p.y*q.x + p.z*q.w
    };
}

quat_t quat_conjugate(const quat_t& q) {
    return {
        q.w,
        -q.x,
        -q.y,
        -q.z
    };
}

vec3_t rotate(const vec3_t& v, const quat_t& q) {
    quat_t v_q = {0.0, v.x, v.y, v.z};
    quat_t q_conj = quat_conjugate(q);
    quat_t r_q = hamilton_product(hamilton_product(q, v_q), q_conj);
    return {r_q.x, r_q.y, r_q.z};
}

/* International Standard Atmosphere. 
 * alt is above sea level and assumes we stay
 * in the troposphere (<11000 m).
*/
double air_density(const double& alt) {
    double T = ISA_T0_TROPO - ISA_L_TROPO*alt;
    double x = std::pow(1 - ISA_L_TROPO*alt / (ISA_T0_TROPO), STANDARD_G / (R_DRY_AIR*ISA_L_TROPO));
    double p = ISA_P0_ATM*x;
    double rho = p / (R_DRY_AIR * T);
    return rho;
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

    void set_inputs(const vecn_t& u) {
        u_ = u;
    }

    void step(double dt) {
        derivatives(t_, x_, u_, y_, k1_);

        add_scaled(x_, k1_, 0.5*dt, temp_);
        derivatives(t_ + 0.5*dt, temp_, u_, y_, k2_);

        add_scaled(x_, k2_, 0.5*dt, temp_);
        derivatives(t_ + 0.5*dt, temp_, u_, y_, k3_);

        add_scaled(x_, k3_, dt, temp_);
        derivatives(t_ + dt, temp_, u_, y_, k4_);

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

    vecn_t report_states() {
        return x_;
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
        vec3_t pos   = {x[0], x[1], x[2]};
        vec3_t vel   = {x[3], x[4], x[5]};
        quat_t q     = {x[6], x[7], x[8], x[9]};
        vec3_t omega = {x[10], x[11], x[12]};
        normalise_quat(q);

        quat_t thrust_b_quat = {0.0, 0.0, u[0], 0.0};
        quat_t q_conj = quat_conjugate(q);
        quat_t thrust_i_quat = hamilton_product(hamilton_product(q, thrust_b_quat), q_conj);
        vec3_t thrust_i = {thrust_i_quat.x, thrust_i_quat.y, thrust_i_quat.z};

        /*
        * (m*v)' = sum(F) 
        *   m*v' = F_thrust - F_weight - F_drag
        *     v' = 1/m (F_thrust - {0, m*g, 0} - 0.5*rho*Cd*v^2*A)
        * 
        * Super basic fist pass for the sim, makes a heap of assumptions.
        */
        vec3_t pos_dt = vel;
        vec3_t vel_dt = {0.0, 0.0, 0.0}; 
        
        double drag_const = 0.5*air_density(pos.y)*ROCKET_CD*ROCKET_A;
        vel_dt.x = (thrust_i.x - vel.x*vel.x*drag_const) / params_.dry_mass;
        vel_dt.y = (thrust_i.y - vel.y*vel.y*drag_const) / params_.dry_mass - STANDARD_G;
        vel_dt.z = (thrust_i.z - vel.z*vel.z*drag_const) / params_.dry_mass;

        /* Kinda a hacky way to do this, oh well. */
        quat_t q_dt = hamilton_product(q, {0, 0.5*omega.x, 0.5*omega.y, 0.5*omega.z});

        vec3_t omega_dt = {0.0, 0.0, 0.0};  // Need to do.
        

        /* Packing. */
        dxdt[0]  = pos_dt.x; 
        dxdt[1]  = pos_dt.y;
        dxdt[2]  = pos_dt.z;
        dxdt[3]  = vel_dt.x;
        dxdt[4]  = vel_dt.y;
        dxdt[5]  = vel_dt.z;
        dxdt[6]  = q_dt.w;
        dxdt[7]  = q_dt.x;
        dxdt[8]  = q_dt.y;
        dxdt[9]  = q_dt.z;
        dxdt[10] = omega_dt.x;
        dxdt[11] = omega_dt.y;
        dxdt[12] = omega_dt.z;
    }

public:
    Rocket(const rocket_params_t& params) 
    : DynamicSystem(13, 1, 0), params_(params) {} // Some fun magic numbers

    void set_state(const rocket_state_t& s) {
        DynamicSystem::set_states({
            s.pos.x, 
            s.pos.y, 
            s.pos.z, 
            s.vel.x, 
            s.vel.y, 
            s.vel.z,
            s.q.w,
            s.q.x,
            s.q.y,
            s.q.z,
            s.omega.x,
            s.omega.y,
            s.omega.z});
    }

    void set_input(const double& thrust) {
        DynamicSystem::set_inputs({thrust});
    }

    rocket_state_t report() {
        vecn_t s = DynamicSystem::report_states();
        return {
            .pos   = {s[0], s[1], s[2]},
            .vel   = {s[3], s[4], s[5]},
            .q     = {s[6], s[7], s[8], s[9]},
            .omega = {s[10], s[11], s[12]}
        };
    }
};


void gui() {
    if (!glfwInit()) {
        std::cout << "Failed to initialise GLFW" << std::endl;
        return;
    }

    GLFWwindow* window = glfwCreateWindow(800, 600, "Dear ImGui Test", nullptr, nullptr);
    if (!window) {
        std::cout << "Failed to create GLFW window (check XLaunch / DISPLAY)" << std::endl;
        glfwTerminate();
        return;
    }

    glfwMakeContextCurrent(window);
    glfwSwapInterval(1);
    IMGUI_CHECKVERSION();
    ImGui::CreateContext();
    ImPlot::CreateContext();
    ImGui::StyleColorsDark();

    ImGui_ImplGlfw_InitForOpenGL(window, true);
    ImGui_ImplOpenGL3_Init("#version 120");

    /* Random test data. */
    std::vector<float> x_data(100), y_data(100);
    for (int i = 0; i < 100; ++i) {
        x_data[i] = i * 0.1f;
        y_data[i] = std::sin(x_data[i]);
    }

    while (!glfwWindowShouldClose(window)) {
        glfwPollEvents();

        ImGui_ImplOpenGL3_NewFrame();
        ImGui_ImplGlfw_NewFrame();
        ImGui::NewFrame();

        /*Aparantly makes it not look like a window in a window... */
        const ImGuiViewport* viewport = ImGui::GetMainViewport();
        ImGui::SetNextWindowPos(viewport->WorkPos);
        ImGui::SetNextWindowSize(viewport->WorkSize);

        ImGuiWindowFlags window_flags = ImGuiWindowFlags_NoTitleBar |
                                        ImGuiWindowFlags_NoResize |
                                        ImGuiWindowFlags_NoMove |
                                        ImGuiWindowFlags_NoCollapse |
                                        ImGuiWindowFlags_NoBringToFrontOnFocus;

        /* GUI Code. */
        ImGui::Begin("Test Window");

        ImGui::Text("Pls work...");
        if (ImPlot::BeginPlot("Test Plot", ImVec2(-1, 250))) {
            ImPlot::SetupAxes("X", "Y");
            ImPlot::PlotLine("sin(t)", x_data.data(), y_data.data(), x_data.size());
            ImPlot::EndPlot();
        }

        ImGui::End();

        /* Rendering. */
        ImGui::Render();
        int display_w, display_h;
        glfwGetFramebufferSize(window, &display_w, &display_h);
        glViewport(0, 0, display_w, display_h);
        glClearColor(0.12f, 0.12f, 0.14f, 1.0f);
        glClear(GL_COLOR_BUFFER_BIT);
        ImGui_ImplOpenGL3_RenderDrawData(ImGui::GetDrawData());

        glfwSwapBuffers(window);
    }

    /* Get rid of it all. */
    ImGui_ImplOpenGL3_Shutdown();
    ImGui_ImplGlfw_Shutdown();
    ImGui::DestroyContext();
    ImPlot::DestroyContext();
    glfwDestroyWindow(window);
    glfwTerminate();    
    return;
}

int main() {
    Rocket ody({.dry_mass = ROCKET_DRY_MASS});

    /* Initial conditions */
    ody.set_state({.pos = {1.0, 800.0, 4.3}, .vel = {0.0, 0.0, 0.0}});
    ody.set_input({THRUST});
    ody.print_current_state();

    for(double t = 0; t < 20; t=t+0.5) {
        if(t > 4 && t < 6) { // Hacky, motor 'off' at 4 s
            ody.set_input({0.0});
        }

        ody.step(0.5);

        if(ody.report().pos.y <= 0.0) {
            std::cout << "Hit the ground." << std::endl;
            break;
        }
        
        std::cout << "t = " << t << std::endl;
        ody.print_current_state();
    }
    return 0;
}

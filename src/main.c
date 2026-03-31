#include <math.h>
#include <stdio.h>

typedef struct {
  double m1;
  double m2;
  double L1;
  double L2;
  double g;
} params;

typedef struct {
  double theta1;
  double theta2;
  double omega1;
  double omega2;
} state;

state derivatives(state s, params p);
state rk4_step(state s, params p, double dt);
double energy(state s, params p);

int main() {
  params set = {2.0, 2.0, 1.0, 1.0, 9.81};
  state init = {M_PI / 2, M_PI / 2, 0, 0};
  double t = 0.0;
  double dt = 0.01;

  state curr = init;
  // double totalE;
  int count = 0;

  while (count < 1000) {
    // totalE = energy(curr, set);
    curr = rk4_step(curr, set, dt);
    t += dt;
    // printf("theta1: %.2f theta2: %.2f omega1: %.2f omega2: %.2f total "
    //        "energy:%.2f\n",
    //        curr.theta1, curr.theta2, curr.omega1, curr.omega2, totalE);
    printf("%.2f %.4f %.4f\n", t, curr.theta1, curr.theta2);

    count++;
  }
}

state derivatives(state s, params p) {
  double omega1 =
      (-p.g * (2 * p.m1 + p.m2) * sin(s.theta1) -
       p.m2 * p.g * sin(s.theta1 - 2 * s.theta2) -
       2 * sin(s.theta1 - s.theta2) * p.m2 *
           (s.omega2 * s.omega2 * p.L2 +
            s.omega1 * s.omega1 * p.L1 * cos(s.theta1 - s.theta2))) /
      (p.L1 * (2 * p.m1 + p.m2 - p.m2 * cos(2 * s.theta1 - 2 * s.theta2)));
  double omega2 =
      (2 * sin(s.theta1 - s.theta2) *
       (s.omega1 * s.omega1 * p.L1 * (p.m1 + p.m2) +
        p.g * (p.m1 + p.m2) * cos(s.theta1) +
        s.omega2 * s.omega2 * p.L2 * p.m2 * cos(s.theta1 - s.theta2))) /
      (p.L2 * (2 * p.m1 + p.m2 - p.m2 * cos(2 * s.theta1 - 2 * s.theta2)));

  state out = {s.omega1, s.omega2, omega1, omega2};
  return out;
}

state rk4_step(state s, params p, double dt) {
  /*
    k1 = derivatives(s)
    k2 = derivatives(s + k1*dt/2)
    k3 = derivatives(s + k2*dt/2)
    k4 = derivatives(s + k2*dt)
    */

  // first step
  state k1 = derivatives(s, p);

  // second step
  state s2;
  s2.theta1 = s.theta1 + k1.theta1 * dt / 2;
  s2.theta2 = s.theta2 + k1.theta2 * dt / 2;
  s2.omega1 = s.omega1 + k1.omega1 * dt / 2;
  s2.omega2 = s.omega2 + k1.omega2 * dt / 2;

  state k2 = derivatives(s2, p);

  // third step
  state s3;
  s3.theta1 = s.theta1 + k2.theta1 * dt / 2;
  s3.theta2 = s.theta2 + k2.theta2 * dt / 2;
  s3.omega1 = s.omega1 + k2.omega1 * dt / 2;
  s3.omega2 = s.omega2 + k2.omega2 * dt / 2;

  state k3 = derivatives(s3, p);

  // fourth step
  state s4;
  s4.theta1 = s.theta1 + k3.theta1 * dt;
  s4.theta2 = s.theta2 + k3.theta2 * dt;
  s4.omega1 = s.omega1 + k3.omega1 * dt;
  s4.omega2 = s.omega2 + k3.omega2 * dt;

  state k4 = derivatives(s4, p);

  // RK4 step
  state out;
  out.theta1 = s.theta1 +
               (k1.theta1 + 2 * k2.theta1 + 2 * k3.theta1 + k4.theta1) * dt / 6;
  out.theta2 = s.theta2 +
               (k1.theta2 + 2 * k2.theta2 + 2 * k3.theta2 + k4.theta2) * dt / 6;
  out.omega1 = s.omega1 +
               (k1.omega1 + 2 * k2.omega1 + 2 * k3.omega1 + k4.omega1) * dt / 6;
  out.omega2 = s.omega2 +
               (k1.omega2 + 2 * k2.omega2 + 2 * k3.omega2 + k4.omega2) * dt / 6;

  return out;
}

/* checks for conservation of mechanical energy */
double energy(state s, params p) {
  // potential energy
  double V1 = -p.m1 * p.g * p.L1 * cos(s.theta1);
  double V2 = -p.m2 * p.g * (p.L1 * cos(s.theta1) + p.L2 * cos(s.theta2));

  // kinetic energy
  double xv1 = s.omega1 * p.L1 * cos(s.theta1);
  double yv1 = s.omega1 * p.L1 * sin(s.theta1);
  double xv2 = xv1 + s.omega2 * p.L2 * cos(s.theta2);
  double yv2 = yv1 + s.omega2 * p.L2 * sin(s.theta2);

  double T1 = 0.5 * p.m1 * (xv1 * xv1 + yv1 * yv1);
  double T2 = 0.5 * p.m2 * (xv2 * xv2 + yv2 * yv2);

  // total energy Total E = Potential Energy + Kinetic Energy
  double totalE = T1 + T2 + V1 + V2;

  return totalE;
}

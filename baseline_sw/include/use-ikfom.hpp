#ifndef USE_IKFOM_H
#define USE_IKFOM_H

#include <IKFoM_toolkit/esekfom/esekfom.hpp>

typedef MTK::vect<3, double> vect3;
typedef MTK::SO3<double> SO3;
typedef MTK::S2<double, 98090, 10000, 1> S2; 
typedef MTK::vect<1, double> vect1;
typedef MTK::vect<2, double> vect2;

MTK_BUILD_MANIFOLD(state_ikfom,
((vect3, vel))
((vect3, bg))
((vect3, ba))
((S2, grav))
((vect3, pos))
((SO3, rot))
);

MTK_BUILD_MANIFOLD(input_ikfom,
((vect3, acc))
((vect3, gyro))
);

MTK_BUILD_MANIFOLD(process_noise_ikfom,
((vect3, ng))
((vect3, na))
((vect3, nbg))
((vect3, nba))
);

MTK::get_cov<process_noise_ikfom>::type process_noise_cov()
{
	MTK::get_cov<process_noise_ikfom>::type cov = MTK::get_cov<process_noise_ikfom>::type::Zero();
	MTK::setDiagonal<process_noise_ikfom, vect3, 0>(cov, &process_noise_ikfom::ng, 0.0001);// 0.03
	MTK::setDiagonal<process_noise_ikfom, vect3, 3>(cov, &process_noise_ikfom::na, 0.0001); // *dt 0.01 0.01 * dt * dt 0.05
	MTK::setDiagonal<process_noise_ikfom, vect3, 6>(cov, &process_noise_ikfom::nbg, 0.00001); // *dt 0.00001 0.00001 * dt *dt 0.3 //0.001 0.0001 0.01
	MTK::setDiagonal<process_noise_ikfom, vect3, 9>(cov, &process_noise_ikfom::nba, 0.00001);   //0.001 0.05 0.0001/out 0.01
	return cov;
}

Eigen::Matrix<double, 18, 1> get_f(state_ikfom &s, const input_ikfom &in)
{
	Eigen::Matrix<double, 18, 1> res = Eigen::Matrix<double, 18, 1>::Zero();
	vect3 omega;
	in.gyro.boxminus(omega, s.bg);
	vect3 a_inertial = s.rot * (in.acc-s.ba); 
	for(int i = 0; i < 3; i++ ){
		res(i) = a_inertial[i] + s.grav[i]; 
		res(i + 12) = s.vel[i];
		res(i + 15) =  omega[i]; 
	}
	return res;
}

Eigen::Matrix<double, 18, 17> df_dx(state_ikfom &s, const input_ikfom &in)
{
	Eigen::Matrix<double, 18, 17> cov = Eigen::Matrix<double, 18, 17>::Zero();
	vect3 acc_;
	in.acc.boxminus(acc_, s.ba);
	vect3 omega;
	in.gyro.boxminus(omega, s.bg);
	cov.template block<3, 3>(0, 3) = -s.rot.toRotationMatrix();
	Eigen::Matrix<state_ikfom::scalar, 2, 1> vec = Eigen::Matrix<state_ikfom::scalar, 2, 1>::Zero();
	Eigen::Matrix<state_ikfom::scalar, 3, 2> grav_matrix;
	s.S2_Mx(grav_matrix, vec, 15);
	cov.template block<3, 2>(0, 9) =  grav_matrix; 
	cov.template block<3, 3>(0, 14) = -s.rot.toRotationMatrix()*MTK::hat(acc_);
	cov.template block<3, 3>(12, 0) = Eigen::Matrix3d::Identity();
	cov.template block<3, 3>(15, 3) = -Eigen::Matrix3d::Identity(); 
	return cov;
}

Eigen::Matrix<double, 18, 12> df_dw(state_ikfom &s, const input_ikfom &in)
{
	Eigen::Matrix<double, 18, 12> cov = Eigen::Matrix<double, 18, 12>::Zero();
	cov.template block<3, 3>(0, 3) = -s.rot.toRotationMatrix();
	cov.template block<3, 3>(3, 6) = Eigen::Matrix3d::Identity();
	cov.template block<3, 3>(6, 9) = Eigen::Matrix3d::Identity();
	cov.template block<3, 3>(15, 0) = -Eigen::Matrix3d::Identity();
	return cov;
}


#endif

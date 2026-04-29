XsecS1_D = triu(XsecS(:,:,2));
XsecS1_U = tril(XsecS(:,:,2))- diag(diag(XsecS(:,:,2)));
e_values = eig( inv( diag(XsecT)-XsecS1_D)*XsecS1_U  );
spec_rad = max(e_values)


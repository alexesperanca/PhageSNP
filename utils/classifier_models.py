import numpy as np
import pandas as pd
from copy import deepcopy
from sklearn.linear_model import LogisticRegression
from sklearn.neighbors import KNeighborsClassifier
from sklearn.tree import DecisionTreeClassifier
from sklearn.svm import SVR
from sklearn.model_selection import RandomizedSearchCV
from sklearn.model_selection import train_test_split
from sklearn.ensemble import RandomForestRegressor
from sklearn.ensemble import VotingClassifier
from sklearn.metrics import accuracy_score, f1_score, precision_score, recall_score


class SupervisedModelOptimization:
    def __init__(
        self,
        train_input: np.ndarray,
        train_output: np.ndarray,
        test_input: np.ndarray = None,
        test_output: np.ndarray = None,
    ):
        """SupervisedModelOptimization is a class to test multiple Supervised Machine Learning models, while tuning the respective best hyperparameters.
        If no test data is assigned, we split 30% of the inputted train data to compose the testing data.

        Args:
            train_input (np.ndarray): Train data input.
            train_output (np.ndarray): Train data output.
            test_input (np.ndarray, optional): Test data input. Defaults to None.
            test_output (np.ndarray, optional): Test data output. Defaults to None.
        """
        if not test_input or not test_output:
            print("No assigned test data, splitting the inputted train data")
            (
                self.train_input,
                self.test_input,
                self.train_output,
                self.test_output,
            ) = self._split_data(train_input, train_output)
        else:
            self.train_input = train_input
            self.test_input = test_input
            self.train_output = train_output
            self.test_output = test_output

        # Attributes
        self.model_estimator = None
        self.model = None
        self.predictions = None

    def summary(self):
        """Method to print the important information. Display of the dataset dimensions and model prediction + results."""
        if self.predictions:
            self.predict()

        print(
            pd.crosstab(
                pd.Series(self.test_output, name="Actual"),
                pd.Series(self.predictions, name="Predicted"),
            )
        )
        accuracy, precision, recall, f1 = self._get_metrics(
            self.test_output, self.predictions
        )
        print(
            "accuracy = %.3f \nprecision = %.3f \nrecall = %.3f \nf1 = %.3f"
            % (accuracy, precision, recall, f1)
        )
        print(
            "Best parameters set found on development set: \n", self.model.best_params_
        )
        print(
            "\n====================================================================================================\n"
        )

    def _get_metrics(y_test: np.ndarray, y_predicted: np.ndarray) -> tuple:
        """Method to return the metrics correlated between the predicted and real Y axis.

        Args:
            y_test (np.ndarray): Real values of Y.
            y_predicted (np.ndarray): Predicted values of Y.

        Returns:
            tuple: Metrics between the predicted and real values of Y.
        """
        accuracy = accuracy_score(y_test, y_predicted)
        precision = precision_score(y_test, y_predicted, average="weighted")
        recall = recall_score(y_test, y_predicted, average="weighted")
        f1 = f1_score(y_test, y_predicted, average="weighted")
        return accuracy, precision, recall, f1

    def _split_data(
        self,
        input: np.ndarray,
        output: np.ndarray,
        division_rate: int = 0.3,
        random_state: int = 42,
    ):
        """Method to split the data according to the input and output samples. The division rate may be altered and is predefined as 30% will be considered as testing data.

        Args:
            input (np.ndarray): Input samples.
            output (np.ndarray): Input data.
            division_rate (int, optional): Division rate to obtain the test data. Defaults to 0.3.
            random_state (int, optional): Number for reproducible output across multiple function calls. Defaults to 42.

        Returns:
            tuple[np.ndarray]: Tuple with each of the divided data.
        """
        return train_test_split(
            input, output, test_size=division_rate, random_state=random_state
        )

    def fit_model(
        self,
        method="Linear Regression",
        cross_val: int = 5,
        n_iter: int = 10,
        error_metric: str = "accuracy",
        estimators: list = [],
    ) -> "SupervisedModelOptimization":
        """Model fit of the chosen one by tuning the best possible hyperparameters in a classification problem. If no several parameters introduced, we fit the respective model.

        Args:
            chosen_model (str, optional): Model chosen to perform the data predictions. Defaults to "Logistic Regression".
            cross_val (int, optional):  Cross-validation splitting value. Defaults to 5.
            n_iter (int, optional):  Number of iterations to run the RandomizedSearchCV. Defaults to 10.
            error_metric (str, optional):  Error metric to evaluate the model performance. Defaults to "accuracy".

        Returns:
            SupervisedModelOptimization: Fitted model.
        """
        if method == "Logistic Regression":
            model_estimator = LogisticRegression()
            params = None
        elif method == "KNN":
            model_estimator = KNeighborsClassifier()
            params = [
                {
                    "n_neighbors": np.arange(1, 25),
                    "weights": ["uniform", "distance"],
                    "p": [1, 2],
                }
            ]
        elif method == "Decision Tree":
            model_estimator = DecisionTreeClassifier()
            params = None
        elif method == "SVM":
            model_estimator = SVR(kernel="linear")
            # Linear probably the best kernel, since it is presumed the relations of the data are linear
            params = [{"C": [1, 10, 20], "gamma": [0.001, 0.0001]}]
        elif method == "Random Forest":
            model_estimator = RandomForestRegressor()
            params = [
                {
                    "n_estimators": [5, 10, 20],
                    "criterion": ["squared_error", "absolute_error"],
                    "max_depth": [5, 10, 20],
                }
            ]
        elif method == "Voting Classifier":
            assert (
                estimators
            ), "For Voting Classifier several created estimators models are required.\nTrain several other by passing different values in the 'method' argument."
            model_estimator = VotingClassifier(estimators, voting="hard")
            params = None

        self.model_estimator = model_estimator

        # If no need for hyper-parameter tuning, we fit the respective model
        if not params:
            self.model = deepcopy(self.model_estimator)
            self.model.fit(self.train_input, self.train_output)
            return self

        # If multiple parameters, we use RandomizedSearchCV for hyper-parameter tuning
        random_search = RandomizedSearchCV(
            estimator=model_estimator,
            param_distributions=params,
            n_iter=n_iter,
            scoring=error_metric,
            cv=cross_val,
            random_state=42,
        )

        self.model = random_search.best_estimator_
        self.model.fit(self.train_input, self.train_output)

        # Return own class instance to allow method chaining
        return self

    def predict(self) -> np.ndarray:
        """Method to return the predictions of the fitted model.

        Returns:
            np.ndarray: Model predictions.
        """
        assert self.model, "Train (through the fit function) a certain model"
        self.predictions = self.model.predict(self.test_input)
        return self.predictions

    def get_model(self) -> object:
        """Method to return the trained model.

        Returns:
            object: Trained model.
        """
        assert self.model, "Train (through the fit function) a certain model"
        return self.model

# Adapted from axonpath/evaluation/segmentation_evaluator.py (https://github.com/paucabar/axonpath)
# Changes: replaced skimage.measure.label with scipy.ndimage.label;
#          evaluate_multiple_thresholds returns list[dict] instead of DataFrame;
#          __init__ no longer re-labels — inputs are expected to be already
#          instance-labeled (unique positive integer per object, 0 = background),
#          as produced by CellposeSAM. Re-labeling would merge touching cells.
import numpy as np
from typing import Tuple


class SegmentationEvaluator:
    """
    Evaluates instance segmentation using object-wise IoU and F1 metrics.

    Expects already instance-labeled arrays (unique positive integer per object,
    0 = background). Do NOT pass binary masks — use label() before calling if needed.
    """

    def __init__(self, ground_truth: np.ndarray, prediction: np.ndarray):
        assert isinstance(ground_truth, np.ndarray), "ground_truth must be a numpy array"
        assert isinstance(prediction, np.ndarray), "prediction must be a numpy array"
        assert ground_truth.shape == prediction.shape, "Shape mismatch between ground truth and prediction"

        self.ground_truth = ground_truth.astype(np.int32)
        self.prediction = prediction.astype(np.int32)
        self.iou_matrix = self._compute_iou_matrix()

    def _compute_iou_matrix(self) -> np.ndarray:
        gt_max = int(self.ground_truth.max())
        pred_max = int(self.prediction.max())

        if gt_max == 0 or pred_max == 0:
            return np.zeros((gt_max, pred_max), dtype=np.float64)

        gt_flat = self.ground_truth.flatten()
        pred_flat = self.prediction.flatten()

        bins_gt = np.arange(-0.5, gt_max + 1.5)
        bins_pred = np.arange(-0.5, pred_max + 1.5)

        intersection, _, _ = np.histogram2d(gt_flat, pred_flat, bins=[bins_gt, bins_pred])
        area_true, _ = np.histogram(self.ground_truth, bins=bins_gt)
        area_pred, _ = np.histogram(self.prediction, bins=bins_pred)

        intersection = intersection[1:, 1:]
        area_true = np.expand_dims(area_true[1:], axis=-1)
        area_pred = np.expand_dims(area_pred[1:], axis=0)
        union = area_true + area_pred - intersection
        union[union == 0] = 1e-9

        return intersection / union

    def _evaluate_at_threshold(self, threshold: float) -> Tuple[float, float, float, int, int, int]:
        n_gt, n_pred = self.iou_matrix.shape

        if n_gt == 0 and n_pred == 0:
            return 1.0, 1.0, 1.0, 0, 0, 0

        if n_gt == 0 or n_pred == 0:
            TP = 0
            FP = n_pred
            FN = n_gt
            f1 = 2 * TP / (2 * TP + FP + FN + 1e-9)
            precision = TP / (TP + FP + 1e-9)
            recall = TP / (TP + FN + 1e-9)
            return f1, precision, recall, TP, FP, FN

        matched_gt = set()
        matched_pred = set()

        gt_indices, pred_indices = np.where(self.iou_matrix > threshold)
        if len(gt_indices) > 0:
            iou_values = self.iou_matrix[gt_indices, pred_indices]
            sort_order = np.argsort(-iou_values)
            for gi, pi in zip(gt_indices[sort_order], pred_indices[sort_order]):
                if gi not in matched_gt and pi not in matched_pred:
                    matched_gt.add(gi)
                    matched_pred.add(pi)

        TP = len(matched_gt)
        FP = n_pred - len(matched_pred)
        FN = n_gt - len(matched_gt)

        precision = TP / (TP + FP + 1e-9)
        recall = TP / (TP + FN + 1e-9)
        f1 = 2 * TP / (2 * TP + FP + FN + 1e-9)

        return f1, precision, recall, TP, FP, FN

    def evaluate_multiple_thresholds(self, image_name: str) -> list[dict]:
        """
        Returns a list of dicts (one per IoU threshold) with metrics for this image.
        """
        rows = []
        for threshold in np.arange(0.5, 0.95, 0.05):
            f1, precision, recall, TP, FP, FN = self._evaluate_at_threshold(float(threshold))
            rows.append({
                "Image_Name": image_name,
                "Threshold": round(float(threshold), 2),
                "F1": f1,
                "Precision": precision,
                "Recall": recall,
                "TP": TP,
                "FP": FP,
                "FN": FN,
            })
        return rows

#include "kELM.h"
#include <Kokkos_Core.hpp>
#include <gtest/gtest.h>

// Test fixture for kELM basic tests
class kELMBasicTest : public ::testing::Test {
protected:
  void SetUp() override {
    // Kokkos is initialized in main()
  }

  void TearDown() override {
    // Cleanup if needed
  }
};

// Test: Create and destroy kELM model
TEST_F(kELMBasicTest, CreateAndDestroy) {
  kELMType elm = nullptr;
  kELMErrorCode ierr;
  const int numNaturalColumns = 10;
  const int numNaturalPatches = 10;

  // Create model
  kELMCreate(numNaturalColumns, numNaturalPatches, 0, &elm, &ierr);

  ASSERT_EQ(ierr, KELM_SUCCESS) << "kELMCreate should succeed";
  ASSERT_NE(elm, nullptr) << "Model should not be null after creation";

  // Destroy model
  kELMDestroy(&elm, &ierr);

  ASSERT_EQ(ierr, KELM_SUCCESS) << "kELMDestroy should succeed";
  ASSERT_EQ(elm, nullptr) << "Model should be null after destruction";
}

// Test: Create with invalid arguments
TEST_F(kELMBasicTest, CreateWithInvalidArguments) {
  kELMType elm = nullptr;
  kELMErrorCode ierr;

  // Zero columns
  kELMCreate(0, 10, 0, &elm, &ierr);
  EXPECT_EQ(ierr, KELM_ERR_INVALID_ARGUMENT) << "Should fail with zero columns";

  // Zero patches
  kELMCreate(10, 0, 0, &elm, &ierr);
  EXPECT_EQ(ierr, KELM_ERR_INVALID_ARGUMENT) << "Should fail with zero patches";

  // Negative columns
  kELMCreate(-5, 10, 0, &elm, &ierr);
  EXPECT_EQ(ierr, KELM_ERR_INVALID_ARGUMENT)
      << "Should fail with negative columns";

  // Negative patches
  kELMCreate(10, -5, 0, &elm, &ierr);
  EXPECT_EQ(ierr, KELM_ERR_INVALID_ARGUMENT)
      << "Should fail with negative patches";

  // Negative urban landunits
  kELMCreate(10, 10, -1, &elm, &ierr);
  EXPECT_EQ(ierr, KELM_ERR_INVALID_ARGUMENT)
      << "Should fail with negative urban landunits";

  // Null status pointer — should not crash
  kELMCreate(10, 10, 0, &elm, nullptr);
  EXPECT_EQ(elm, nullptr)
      << "Model should remain null when status is nullptr";
}

// Test: Destroy with invalid arguments
TEST_F(kELMBasicTest, DestroyWithInvalidArguments) {
  kELMErrorCode ierr;

  // Null model pointer
  kELMDestroy(nullptr, &ierr);
  EXPECT_EQ(ierr, KELM_ERR_INVALID_ARGUMENT)
      << "Should fail with null model pointer";

  // Already-null model
  kELMType elm = nullptr;
  kELMDestroy(&elm, &ierr);
  EXPECT_EQ(ierr, KELM_ERR_INVALID_ARGUMENT)
      << "Should fail with already null model";
}

// Main function to initialize Kokkos and run tests
int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);

  Kokkos::initialize(argc, argv);
  int result = RUN_ALL_TESTS();
  Kokkos::finalize();

  return result;
}
